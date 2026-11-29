#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <occ/core/log.h>
#include <occ/qm/cc/ci.h>
#include <occ/qm/cc/thc.h>
#include <occ/qm/hf.h>
#include <occ/qm/integral_engine.h>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif
// OCC_DENSITY_CBLAS (set for this file by a consumer that links a threaded CBLAS, as for density.cpp): the GEMMs of
// the sigma vector and the RDMs as threaded cblas_dgemm calls and the string loops under OpenMP; else Eigen
#ifdef OCC_DENSITY_CBLAS
extern "C" void cblas_dgemm(int layout, int transa, int transb, int m, int n, int k, double alpha, const double *a,
                            int lda, const double *b, int ldb, double beta, double *c, int ldc);
#endif

// Determinant CI in the alpha/beta string factorisation (Knowles & Handy, CPL
// 111, 315 (1984); Olsen et al., JCP 89, 2185 (1988); DOIs not checked). With
// E_tu = sum_s a+_ts a_us, H = sum_tu h'_tu E_tu + 1/2 sum_tuvw (tu|vw) E_tu E_vw
// and h'_tu = h_tu - 1/2 sum_v (tv|vu); the sigma vector goes through the
// resolution of the identity D_vw(K) = <K|E_vw|c>, G_tu(K) = 1/2 sum_vw (tu|vw)
// D_vw(K), sigma(I) = sum_K <I|E_tu|K> G_tu(K), the middle step one GEMM per
// block of K. The same D give the RDMs: <E_tu E_vw> = sum_K D_ut(K) D_vw(K).

namespace occ::qm::cc {

namespace {

using T4 = Eigen::Tensor<double, 4>;

int popcount64(uint64_t x) {
  int n = 0;
  for (; x; x &= x - 1)
    n++;
  return n;
}

// every n-bit mask with k bits set, ascending (Gosper's next-combination step)
std::vector<uint64_t> strings(const int n, const int k) {
  std::vector<uint64_t> s;
  if (k < 0 || k > n)
    return s;
  if (k == 0) {
    s.push_back(0);
    return s;
  }
  uint64_t x = (k == 64) ? ~uint64_t(0) : ((uint64_t(1) << k) - 1);
  while (true) {
    s.push_back(x);
    const uint64_t c = x & (~x + 1), r = x + c;
    if (r == 0)
      break;
    x = (((r ^ x) >> 2) / c) | r;
    if (n < 64 && (x >> n) != 0)
      break;
  }
  return s;
}

// J = a+_t a_u S: target string, the orbitals and the sign; t == u (number
// operator) included
struct Excitation {
  int target;
  int t, u;
  double sign;
};

std::vector<std::vector<Excitation>> excitations(const std::vector<uint64_t> &str, const int n) {
  std::vector<std::vector<Excitation>> list(str.size());
  for (size_t i = 0; i < str.size(); i++) {
    const uint64_t S = str[i];
    for (int u = 0; u < n; u++) {
      if (!(S >> u & 1))
        continue;
      const uint64_t S1 = S & ~(uint64_t(1) << u);
      // a_u: (-1)^(occupied below u); a+_t on what is left: (-1)^(occupied below t)
      const int below_u = popcount64(S & ((uint64_t(1) << u) - 1));
      for (int t = 0; t < n; t++) {
        if (S1 >> t & 1)
          continue;
        const uint64_t J = S1 | (uint64_t(1) << t);
        const int below_t = popcount64(S1 & ((uint64_t(1) << t) - 1));
        const int j = static_cast<int>(std::lower_bound(str.begin(), str.end(), J) - str.begin());
        list[i].push_back({j, t, u, ((below_u + below_t) & 1) ? -1.0 : 1.0});
      }
    }
  }
  return list;
}

// C = alpha op(A) op(B) + beta C, column-major
void gemm(const Mat &A, const bool ta, const Mat &B, const bool tb, const double beta, Mat &C) {
#ifdef OCC_DENSITY_CBLAS
  // CblasColMajor = 102, CblasNoTrans = 111, CblasTrans = 112
  const int m = static_cast<int>(ta ? A.cols() : A.rows()), k = static_cast<int>(ta ? A.rows() : A.cols());
  const int n = static_cast<int>(tb ? B.rows() : B.cols());
  cblas_dgemm(102, ta ? 112 : 111, tb ? 112 : 111, m, n, k, 1.0, A.data(), static_cast<int>(A.rows()), B.data(),
              static_cast<int>(B.rows()), beta, C.data(), static_cast<int>(C.rows()));
#else
  if (beta == 0.0)
    C.setZero();
  if (ta && tb)
    C.noalias() += A.transpose() * B.transpose();
  else if (ta)
    C.noalias() += A.transpose() * B;
  else if (tb)
    C.noalias() += A * B.transpose();
  else
    C.noalias() += A * B;
#endif
}

struct Space {
  int n{0}, na{0}, nb{0};
  std::vector<uint64_t> A, B;
  std::vector<std::vector<Excitation>> EA, EB;
  size_t dim() const { return A.size() * B.size(); }
};

// the alpha (spin 0) or beta (spin 1) part of D_vw(K) = <K|E_vw|c> at row v*n+w,
// for K in alpha strings [ka0, ka1): column k is K = (ka0 + k / nB, k % nB). An
// excitation J = a+_t a_u K of K's list is <J|E_tu|K>, so <K|E_ut|J> and row u*n+t
void build_D(const Space &s, const Vec &c, const int ka0, const int ka1, const int spin, Mat &D) {
  const int nB = static_cast<int>(s.B.size()), n2 = s.n * s.n;
  const int m = (ka1 - ka0) * nB;
  D.setZero(n2, m);
#pragma omp parallel for schedule(static)
  for (int k = 0; k < m; k++) {
    const int ka = ka0 + k / nB, kb = k % nB;
    double *d = D.data() + static_cast<size_t>(k) * n2;
    if (spin == 0)
      for (const Excitation &e : s.EA[ka])
        d[static_cast<size_t>(e.u) * s.n + e.t] += e.sign * c[static_cast<size_t>(e.target) * nB + kb];
    else
      for (const Excitation &e : s.EB[kb])
        d[static_cast<size_t>(e.u) * s.n + e.t] += e.sign * c[static_cast<size_t>(ka) * nB + e.target];
  }
}

// alpha strings per block: D (two spins) and G hold n^2 doubles per determinant
int block_rows(const Space &s, const size_t max_memory_mb) {
  const size_t per_row = 3 * static_cast<size_t>(s.n) * s.n * s.B.size() * sizeof(double);
  const size_t budget = std::max<size_t>(max_memory_mb, 64) * 1024 * 1024 / 4;
  return static_cast<int>(std::clamp<size_t>(budget / std::max<size_t>(per_row, 1), 1, s.A.size()));
}

struct Hamiltonian {
  Vec h1;   // h'_vw at v*n+w
  Mat V;    // 1/2 (tu|vw) as (n^2 x n^2), rows t*n+u
  Vec diag; // H_II
};

Vec sigma(const Space &s, const Hamiltonian &H, const Vec &c, const int rows) {
  const int nA = static_cast<int>(s.A.size()), nB = static_cast<int>(s.B.size()), n2 = s.n * s.n;
  Vec out = Vec::Zero(c.size());
#ifdef _OPENMP
  const int nthr = omp_get_max_threads();
#else
  const int nthr = 1;
#endif
  std::vector<Vec> part(nthr);
  Mat Da, Db, G;
  for (int ka0 = 0; ka0 < nA; ka0 += rows) {
    const int ka1 = std::min(nA, ka0 + rows), m = (ka1 - ka0) * nB;
    build_D(s, c, ka0, ka1, 0, Da);
    build_D(s, c, ka0, ka1, 1, Db);
    Da += Db;
    // one-electron part, gathered at K itself
    out.segment(static_cast<size_t>(ka0) * nB, m) += Da.transpose() * H.h1;
    G.resize(n2, m);
    gemm(H.V, false, Da, false, 0.0, G);
    // two-electron part, scattered from K to I = a+_t a_u K; a private sigma per thread
#pragma omp parallel
    {
#ifdef _OPENMP
      Vec &p = part[omp_get_thread_num()];
#else
      Vec &p = part[0];
#endif
      if (p.size() != c.size())
        p = Vec::Zero(c.size());
#pragma omp for schedule(static)
      for (int k = 0; k < m; k++) {
        const int ka = ka0 + k / nB, kb = k % nB;
        const double *g = G.data() + static_cast<size_t>(k) * n2;
        for (const Excitation &e : s.EA[ka])
          p[static_cast<size_t>(e.target) * nB + kb] += e.sign * g[static_cast<size_t>(e.t) * s.n + e.u];
        for (const Excitation &e : s.EB[kb])
          p[static_cast<size_t>(ka) * nB + e.target] += e.sign * g[static_cast<size_t>(e.t) * s.n + e.u];
      }
    }
  }
  for (const Vec &p : part)
    if (p.size() == c.size())
      out += p;
  return out;
}

// spin-resolved 1-RDM, spin-summed 2-RDM and its alpha-beta block of c (normalised)
void rdms(const Space &s, const Vec &c, const int rows, CIRoot &r) {
  const int nA = static_cast<int>(s.A.size()), nB = static_cast<int>(s.B.size()), n = s.n, n2 = n * n;
  Vec ga = Vec::Zero(n2), gb = Vec::Zero(n2);
  Mat M = Mat::Zero(n2, n2), Mab = Mat::Zero(n2, n2), Da, Db, Dt;
  for (int ka0 = 0; ka0 < nA; ka0 += rows) {
    const int ka1 = std::min(nA, ka0 + rows), m = (ka1 - ka0) * nB;
    build_D(s, c, ka0, ka1, 0, Da);
    build_D(s, c, ka0, ka1, 1, Db);
    const Eigen::Map<const Vec> ck(c.data() + static_cast<size_t>(ka0) * nB, m);
    // gamma_vw = <c|E_vw|c> = sum_K c_K D_vw(K), at v*n+w already
    ga += Da * ck;
    gb += Db * ck;
    Dt = Da + Db;
    gemm(Dt, false, Dt, true, 1.0, M);
    gemm(Da, false, Db, true, 1.0, Mab);
  }
  r.g1a = ga;
  r.g1b = gb;
  r.G.resize(static_cast<size_t>(n2) * n2);
  r.Gab.resize(static_cast<size_t>(n2) * n2);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++)
      for (int v = 0; v < n; v++)
        for (int w = 0; w < n; w++) {
          const size_t i = ((static_cast<size_t>(t) * n + u) * n + v) * n + w;
          //<E_tu E_vw> = sum_K <c|E_tu|K><K|E_vw|c> = sum_K D_ut(K) D_vw(K); normal order takes delta_uv gamma_tw off
          r.G[i] = M(u * n + t, v * n + w) - (u == v ? ga[t * n + w] + gb[t * n + w] : 0.0);
          r.Gab[i] = Mab(u * n + t, v * n + w);
        }
}

// both index pairs of a [((t n + u) n + v) n + w] array rotated: X'_abcd = sum U_ta U_ub U_vc U_wd X_tuvw
Vec rotate2(const Vec &g, const Mat &U) {
  const int n = static_cast<int>(U.rows()), n2 = n * n;
  // column-major (n2 x n2): row v*n+w, column t*n+u; each column, read as (n x n) column-major, is a(w, v)
  auto pair_rotate = [&](const Mat &A) {
    Mat B(n2, A.cols());
    for (int c = 0; c < A.cols(); c++) {
      const Eigen::Map<const Mat> a(A.col(c).data(), n, n);
      const Mat b = U.transpose() * a * U;
      B.col(c) = Eigen::Map<const Vec>(b.data(), n2);
    }
    return B;
  };
  const Mat X = pair_rotate(Eigen::Map<const Mat>(g.data(), n2, n2));
  const Mat Z = pair_rotate(X.transpose()).transpose();
  return Eigen::Map<const Vec>(Z.data(), Z.size());
}

Vec rotate1(const Vec &g, const Mat &U) {
  const int n = static_cast<int>(U.rows());
  const Mat b = U.transpose() * Eigen::Map<const Mat>(g.data(), n, n) * U;
  return Eigen::Map<const Vec>(b.data(), static_cast<Eigen::Index>(n) * n);
}

} // namespace

ActiveSpace active_space(const Wavefunction &scf, const CIOptions &opts) {
  if (scf.mo.kind != SpinorbitalKind::Restricted)
    throw std::runtime_error("CASCI: the reference must be restricted (RHF)");
  const int nmo = static_cast<int>(scf.mo.C.cols());
  const int N = static_cast<int>(2 * scf.mo.n_alpha);
  int ni = opts.n_internal, ne = opts.n_active_electrons, n = opts.n_active;
  if (ni < 0)
    ni = ne < 0 ? 0 : (N - ne) / 2;
  if (ne < 0)
    ne = N - 2 * ni;
  if (n <= 0)
    n = nmo - ni;
  if (ni < 0 || ne < 0 || N - 2 * ni != ne || ni + n > nmo)
    throw std::runtime_error("CASCI: inconsistent active space (" + std::to_string(ne) + " electrons in " +
                             std::to_string(n) + " orbitals above " + std::to_string(ni) + " internal)");
  ActiveSpace as;
  as.n_internal = ni;
  as.n_active = n;
  as.n_electrons = ne;
  // integrals over internal + active MOs; the internal orbitals fold into the core energy and h
  HartreeFock hf(scf.basis);
  Mat Hao = hf.compute_kinetic_matrix() + hf.compute_nuclear_attraction_matrix();
  if (hf.have_effective_core_potentials())
    Hao += hf.compute_effective_core_potential_matrix();
  const int nx = ni + n;
  const Mat Cx = scf.mo.C.leftCols(nx);
  const Mat hx = Cx.transpose() * Hao * Cx;
  IntegralEngine engine(scf.basis);
  const T4 eri = mo_eri_general(engine, Cx, Cx, Cx, Cx);
  double ecore = hf.nuclear_repulsion_energy();
  for (int i = 0; i < ni; i++) {
    ecore += 2.0 * hx(i, i);
    for (int j = 0; j < ni; j++)
      ecore += 2.0 * eri(i, i, j, j) - eri(i, j, j, i);
  }
  as.e_core = ecore;
  as.h = Mat::Zero(n, n);
  as.eri.resize(n * n, n * n);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++) {
      double v = hx(ni + t, ni + u);
      for (int i = 0; i < ni; i++)
        v += 2.0 * eri(ni + t, ni + u, i, i) - eri(ni + t, i, i, ni + u);
      as.h(t, u) = v;
      for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
          as.eri(t * n + u, a * n + b) = eri(ni + t, ni + u, ni + a, ni + b);
    }
  return as;
}

// the string space and the sigma-vector Hamiltonian of an active space
static CIResult setup(const ActiveSpace &as, const CIOptions &opts, Space &s, Hamiltonian &H) {
  const int ni = as.n_internal, ne = as.n_electrons, mult = std::max(1, opts.multiplicity);
  if (ne > 2 * as.n_active || ((ne + mult - 1) & 1) || mult - 1 > ne)
    throw std::runtime_error("CASCI: inconsistent active space (" + std::to_string(ne) + " electrons in " +
                             std::to_string(as.n_active) + " orbitals, multiplicity " + std::to_string(mult) + ")");
  if (as.n_active > 64)
    throw std::runtime_error("CASCI: more than 64 active orbitals");
  CIResult res;
  res.n_internal = ni;
  res.n_active = as.n_active;
  res.n_alpha = (ne + mult - 1) / 2;
  res.n_beta = ne - res.n_alpha;
  res.e_core = as.e_core;
  s.n = as.n_active;
  s.na = res.n_alpha;
  s.nb = res.n_beta;
  s.A = strings(s.n, s.na);
  s.B = strings(s.n, s.nb);
  s.EA = excitations(s.A, s.n);
  s.EB = excitations(s.B, s.n);
  res.alpha_strings = s.A;
  res.beta_strings = s.B;
  const int n = s.n, n2 = n * n;
  const Mat &h = as.h;
  auto eri = [&](int t, int u, int v, int w) { return as.eri(t * n + u, v * n + w); };
  occ::log::debug("CASCI({},{}) above {} internal orbitals: {} x {} = {} determinants", ne, n, ni, s.A.size(),
                  s.B.size(), s.dim());
  H.h1.resize(n2);
  H.V.resize(n2, n2);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++) {
      double hp = h(t, u);
      for (int v = 0; v < n; v++) {
        hp -= 0.5 * eri(t, v, v, u);
        for (int w = 0; w < n; w++)
          H.V(t * n + u, v * n + w) = 0.5 * eri(t, u, v, w);
      }
      H.h1[t * n + u] = hp;
    }
  // the diagonal from the occupations, with h itself (not h')
  const size_t dim = s.dim();
  H.diag.resize(dim);
  const int nB = static_cast<int>(s.B.size());
#pragma omp parallel for schedule(static)
  for (int ia = 0; ia < static_cast<int>(s.A.size()); ia++)
    for (int ib = 0; ib < nB; ib++) {
      const uint64_t a = s.A[ia], b = s.B[ib];
      double e = 0.0;
      for (int t = 0; t < n; t++) {
        const int at = a >> t & 1, bt = b >> t & 1;
        if (!(at | bt))
          continue;
        e += (at + bt) * h(t, t);
        for (int u = 0; u < n; u++) {
          const int au = a >> u & 1, bu = b >> u & 1;
          e += 0.5 * (at + bt) * (au + bu) * eri(t, t, u, u) -
               0.5 * (at * au + bt * bu) * eri(t, u, u, t);
        }
      }
      H.diag[static_cast<size_t>(ia) * nB + ib] = e;
    }
  return res;
}

struct CIOperator::Impl {
  Space s;
  Hamiltonian H;
  int rows{1};
  double ecore{0.0};
};

CIOperator::CIOperator(const ActiveSpace &as, const CIOptions &opts) {
  auto p = std::make_shared<Impl>();
  setup(as, opts, p->s, p->H);
  p->rows = block_rows(p->s, opts.max_memory_mb);
  p->ecore = as.e_core;
  impl_ = p;
}

double CIOperator::e_core() const { return impl_->ecore; }

Vec CIOperator::sigma(const Vec &c, const Mat &dh) const {
  if (dh.size() == 0)
    return occ::qm::cc::sigma(impl_->s, impl_->H, c, impl_->rows);
  Hamiltonian H = impl_->H;
  const int n = impl_->s.n;
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++)
      H.h1[t * n + u] += dh(t, u);
  return occ::qm::cc::sigma(impl_->s, H, c, impl_->rows);
}

Vec CIOperator::one_electron(const Mat &dh, const Vec &c) const {
  const Space &s = impl_->s;
  const int nA = static_cast<int>(s.A.size()), nB = static_cast<int>(s.B.size()), n = s.n;
  Vec h(n * n);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++)
      h[t * n + u] = dh(t, u);
  Vec out = Vec::Zero(c.size());
  Mat Da, Db;
  for (int ka0 = 0; ka0 < nA; ka0 += impl_->rows) {
    const int ka1 = std::min(nA, ka0 + impl_->rows), m = (ka1 - ka0) * nB;
    build_D(s, c, ka0, ka1, 0, Da);
    build_D(s, c, ka0, ka1, 1, Db);
    out.segment(static_cast<size_t>(ka0) * nB, m) += (Da + Db).transpose() * h;
  }
  return out;
}

Mat CIOperator::transition_g(const Vec &c, const Vec &v) const {
  const Space &s = impl_->s;
  const int nA = static_cast<int>(s.A.size()), nB = static_cast<int>(s.B.size()), n = s.n;
  Vec g = Vec::Zero(n * n);
  Mat Da, Db;
  for (int ka0 = 0; ka0 < nA; ka0 += impl_->rows) {
    const int ka1 = std::min(nA, ka0 + impl_->rows), m = (ka1 - ka0) * nB;
    const Eigen::Map<const Vec> ck(c.data() + static_cast<size_t>(ka0) * nB, m), vk(v.data() + static_cast<size_t>(ka0) * nB, m);
    build_D(s, c, ka0, ka1, 0, Da);
    build_D(s, c, ka0, ka1, 1, Db);
    g += (Da + Db) * vk;
    build_D(s, v, ka0, ka1, 0, Da);
    build_D(s, v, ka0, ka1, 1, Db);
    g += (Da + Db) * ck;
  }
  Mat G(n, n);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++)
      G(t, u) = g[t * n + u];
  return G;
}

CIRoot CIOperator::state(const Vec &c) const {
  CIRoot r;
  r.c = c / c.norm();
  r.energy = r.c.dot(occ::qm::cc::sigma(impl_->s, impl_->H, r.c, impl_->rows)) + impl_->ecore;
  rdms(impl_->s, r.c, impl_->rows, r);
  return r;
}

CIRoot ci_state(const ActiveSpace &as, const CIOptions &opts, const Vec &c) {
  Space s;
  Hamiltonian H;
  setup(as, opts, s, H);
  if (c.size() != static_cast<Eigen::Index>(s.dim()))
    throw std::runtime_error("CASCI: the CI vector does not match the active space");
  const int rows = block_rows(s, opts.max_memory_mb);
  CIRoot r;
  r.c = c / c.norm();
  r.energy = r.c.dot(sigma(s, H, r.c, rows)) + as.e_core;
  rdms(s, r.c, rows, r);
  return r;
}

Vec ci_sigma(const ActiveSpace &as, const CIOptions &opts, const Vec &c) {
  Space s;
  Hamiltonian H;
  setup(as, opts, s, H);
  if (c.size() != static_cast<Eigen::Index>(s.dim()))
    throw std::runtime_error("CASCI: the CI vector does not match the active space");
  return sigma(s, H, c, block_rows(s, opts.max_memory_mb));
}

CIResult ci_solve(const ActiveSpace &as, const CIOptions &opts, const std::vector<Vec> &guess) {
  Space s;
  Hamiltonian H;
  CIResult res = setup(as, opts, s, H);
  const int n = s.n, ne = as.n_electrons, mult = std::max(1, opts.multiplicity);
  const double ecore = as.e_core;
  const size_t dim = s.dim();
  const int rows = block_rows(s, opts.max_memory_mb);

  // Davidson on the lowest roots. Roots of another spin are dropped after convergence on <S^2>, so spare roots
  // are solved for when the space holds higher spins; with Sz = 0 the swap symmetry below removes the other parity
  const int want = std::max(1, opts.nroots);
  const bool higher_spin = s.na > 0 && s.nb > 0 && s.nb < n && s.na < n;
  auto solve = [&](int nsolve) {
    res.roots.clear();
    const int maxsub = std::min<int>(static_cast<int>(dim),
                                     opts.max_subspace > 0 ? opts.max_subspace : std::max(12, 6 * nsolve));
    std::vector<size_t> order(dim);
    for (size_t i = 0; i < dim; i++)
      order[i] = i;
    const size_t nguess = std::min<size_t>(dim, 4 * static_cast<size_t>(maxsub));
    std::partial_sort(order.begin(), order.begin() + nguess, order.end(),
                      [&](size_t x, size_t y) { return H.diag[x] < H.diag[y]; });
    //Sz = 0: H commutes with the alpha <-> beta string swap T, (Tc)(Ia, Ib) = c(Ib, Ia); in this ordering even S are
    //even under T and odd S odd, so the trial space is kept in the eigenspace of the requested parity and the triplets
    //of a singlet search (the singlets of a triplet one) never enter
    const bool swap = s.na == s.nb;
    const double parity = ((mult - 1) / 2) % 2 == 0 ? 1.0 : -1.0;
    auto symmetrise = [&](Vec &v) {
      if (!swap)
        return;
      const int nS = static_cast<int>(s.A.size());
      for (int ia = 0; ia < nS; ia++)
        for (int ib = ia; ib < nS; ib++) {
          const size_t x = static_cast<size_t>(ia) * nS + ib, y = static_cast<size_t>(ib) * nS + ia;
          const double m = 0.5 * (v[x] + parity * v[y]);
          v[x] = m;
          v[y] = parity * m;
        }
    };
    std::vector<Vec> V, S;
    // normalised before the projection, so a correction is judged by its direction: an absolute cut dropped the
    // small corrections of nearly converged roots and the Davidson stalled above ~1e-8 / gap
    auto add = [&](Vec v) {
      symmetrise(v);
      const double n0 = v.norm();
      if (n0 == 0.0)
        return false;
      v /= n0;
      for (int pass = 0; pass < 2; pass++)
        for (const Vec &b : V)
          v -= b.dot(v) * b;
      const double nv = v.norm();
      if (nv < 1e-10)
        return false;
      V.push_back(v / nv);
      S.push_back(sigma(s, H, V.back(), rows));
      return true;
    };
    for (size_t k = 0; k < guess.size() && static_cast<int>(V.size()) < nsolve; k++)
      if (guess[k].size() == static_cast<Eigen::Index>(dim))
        add(guess[k]);
    for (size_t k = 0; k < nguess && static_cast<int>(V.size()) < nsolve; k++) {
      Vec v = Vec::Zero(dim);
      v[order[k]] = 1.0;
      add(v);
    }
    nsolve = std::min<int>(nsolve, static_cast<int>(V.size()));
    Vec theta;
    Mat Y;
    std::vector<Vec> Xprev, SXprev;
    bool converged = false;
    int it = 0;
    for (; it < opts.max_iter && !converged; it++) {
      const int m = static_cast<int>(V.size());
      Mat Hs(m, m);
      for (int i = 0; i < m; i++)
        for (int j = i; j < m; j++)
          Hs(i, j) = Hs(j, i) = V[i].dot(S[j]);
      Eigen::SelfAdjointEigenSolver<Mat> es(Hs);
      theta = es.eigenvalues().head(nsolve);
      Y = es.eigenvectors().leftCols(nsolve);
      std::vector<Vec> corr, X(nsolve), SX(nsolve);
      double worst = 0.0;
      for (int k = 0; k < nsolve; k++) {
        X[k] = Vec::Zero(dim);
        SX[k] = Vec::Zero(dim);
        for (int i = 0; i < m; i++) {
          X[k] += Y(i, k) * V[i];
          SX[k] += Y(i, k) * S[i];
        }
        Vec r = SX[k] - theta[k] * X[k];
        const double rn = r.cwiseAbs().maxCoeff();
        worst = std::max(worst, rn);
        if (rn > opts.tol) {
          for (size_t i = 0; i < dim; i++) {
            const double d = theta[k] - H.diag[i];
            r[i] /= std::abs(d) > 1e-8 ? d : (d < 0 ? -1e-8 : 1e-8);
          }
          corr.push_back(r);
        }
      }
      if (corr.empty()) {
        converged = true;
        break;
      }
      if (m + static_cast<int>(corr.size()) > maxsub) {
        // thick restart: the current Ritz vectors and those of the iteration before (with their sigma vectors), which
        // keep the direction a plain collapse loses and the convergence linear-slow
        std::vector<Vec> nv, ns;
        for (int k = 0; k < nsolve; k++) {
          nv.push_back(X[k]);
          ns.push_back(SX[k]);
        }
        for (size_t k = 0; k < Xprev.size(); k++) {
          nv.push_back(Xprev[k]);
          ns.push_back(SXprev[k]);
        }
        V.clear();
        S.clear();
        for (size_t i = 0; i < nv.size(); i++) {
          Vec v = nv[i], sv = ns[i];
          for (int pass = 0; pass < 2; pass++)
            for (size_t j = 0; j < V.size(); j++) {
              const double p = V[j].dot(v);
              v -= p * V[j];
              sv -= p * S[j];
            }
          const double nn = v.norm();
          if (nn < 1e-8)
            continue;
          V.push_back(v / nn);
          S.push_back(sv / nn);
        }
        // sigma afresh: the combined ones carry the round-off of every earlier restart, a residual floor near 1e-8
        for (size_t i = 0; i < V.size(); i++)
          S[i] = sigma(s, H, V[i], rows);
      }
      Xprev.swap(X);
      SXprev.swap(SX);
      bool grew = false;
      for (Vec &r : corr)
        grew = add(r) || grew;
      if (!grew) {
        occ::log::warn("CASCI: Davidson subspace no longer grows (max residual {:.2e})", worst);
        converged = worst < 1e-6;
        break;
      }
    }
    if (!converged)
      throw std::runtime_error("CASCI: Davidson did not converge in " + std::to_string(opts.max_iter) +
                               " iterations");
    res.iterations = it;
    // roots, their densities and <S^2> = Sz^2 + N/2 - sum_tu <a+_ta a+_ub a_tb a_ua>; those of the requested spin kept
    const double target = 0.25 * (mult - 1) * (mult + 1), sz = 0.5 * (s.na - s.nb);
    const int m = static_cast<int>(V.size());
    for (int k = 0; k < nsolve && static_cast<int>(res.roots.size()) < want; k++) {
      Vec x = Vec::Zero(dim);
      for (int i = 0; i < m; i++)
        x += Y(i, k) * V[i];
      x /= x.norm();
      CIRoot r;
      r.c = x;
      r.energy = theta[k] + ecore;
      rdms(s, x, rows, r);
      double sab = 0.0;
      for (int t = 0; t < n; t++)
        for (int u = 0; u < n; u++)
          sab += r.Gab[((static_cast<size_t>(t) * n + u) * n + u) * n + t];
      r.s2 = sz * sz + 0.5 * ne - sab;
      if (std::abs(r.s2 - target) > 1e-4) {
        occ::log::info("CASCI: root at {:.10f} Eh has <S^2> = {:.6f}, not {:.6f}: skipped", r.energy, r.s2, target);
        continue;
      }
      res.roots.push_back(std::move(r));
    }
    return static_cast<int>(res.roots.size()) >= want;
  };
  // a higher spin of the same swap parity (a quintet in a singlet search, as for stretched N2) can lie below the
  // requested roots: more roots until enough of the requested spin are among them
  int nsolve = std::min<int>(static_cast<int>(dim), want + (higher_spin ? std::max(2, want) : 0));
  while (!solve(nsolve)) {
    if (nsolve >= static_cast<int>(dim))
      throw std::runtime_error("CASCI: only " + std::to_string(res.roots.size()) + " of " + std::to_string(want) +
                               " roots of multiplicity " + std::to_string(mult) + " in the whole space");
    nsolve = std::min<int>(static_cast<int>(dim), 2 * nsolve);
  }
  return res;
}

CIResult casci(const Wavefunction &scf, const CIOptions &opts) {
  const ActiveSpace as = active_space(scf, opts);
  occ::log::info("CASCI({},{}) above {} internal orbitals", as.n_electrons, as.n_active, as.n_internal);
  CIResult res = ci_solve(as, opts);
  const int nmo = static_cast<int>(scf.mo.C.cols()), ni = as.n_internal, n = as.n_active;
  const int want = static_cast<int>(res.roots.size());
  // natural active orbitals of the selected root, and every root's RDMs in them
  res.root = std::clamp(opts.root, 0, want - 1);
  const CIRoot &sel = res.roots[res.root];
  Mat g1(n, n);
  for (int t = 0; t < n; t++)
    for (int u = 0; u < n; u++)
      g1(t, u) = sel.g1a[static_cast<size_t>(t) * n + u] + sel.g1b[static_cast<size_t>(t) * n + u];
  Eigen::SelfAdjointEigenSolver<Mat> no(0.5 * (g1 + g1.transpose()));
  const Vec occ_act = no.eigenvalues().reverse();
  res.U = no.eigenvectors().rowwise().reverse();
  for (CIRoot &r : res.roots) {
    r.g1a = rotate1(r.g1a, res.U);
    r.g1b = rotate1(r.g1b, res.U);
    r.G = rotate2(r.G, res.U);
    r.Gab = rotate2(r.Gab, res.U);
  }
  Wavefunction &nat = res.natural;
  nat = scf;
  nat.mo.C.middleCols(ni, n) = scf.mo.C.middleCols(ni, n) * res.U;
  res.occupations = Vec::Zero(nmo);
  res.occupations.head(ni).setConstant(2.0);
  res.occupations.segment(ni, n) = occ_act;
  nat.mo.occupation = 0.5 * res.occupations;
  nat.mo.energies = Vec::Zero(nmo);
  nat.mo.D = 0.5 * nat.mo.C * res.occupations.asDiagonal() * nat.mo.C.transpose();
  nat.method = "CASCI";
  nat.energy.total = sel.energy;
  return res;
}

} // namespace occ::qm::cc
