#include <algorithm>
#include <chrono>
#include <memory>
#include <occ/dft/dft_method.h>
#include <occ/dft/fxc.h>
#include <occ/gto/gto.h>
#include <occ/numint/molecular_grid.h>
#include <stdexcept>
#include <vector>
#include <xc.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef OCC_DENSITY_CBLAS
extern "C" void cblas_dgemm(int layout, int transa, int transb, int m, int n, int k, double alpha, const double *a,
                            int lda, const double *b, int ldb, double beta, double *c, int ldc);
#endif

// The kernel as the second variation of E_xc[rho_a, rho_b, s_aa, s_ab, s_bb] at
// rho_a = rho_b = rho / 2, for transition densities t = phi_i phi_a with
// delta rho_a = t, delta rho_b = +t (singlet) or -t (triplet), u = g . grad t,
// g = grad rho_a. f_ia,jb = sum_p w_p [A t t' + Bc (t u' + u t') + C u u' + D grad t . grad t'],
// half the bilinear second variation, from libxc's polarized arrays
// v2rho2 (aa, ab, bb), v2rhosigma (a.aa, a.ab, a.bb, b.aa, b.ab, b.bb),
// v2sigma2 (aa.aa, aa.ab, aa.bb, ab.ab, ab.bb, bb.bb) and vsigma (aa, ab, bb):
//   singlet A = r0 + r1, Bc = sum rs, C = 2 (s0 + s3 + s5 + 2 (s1 + s2 + s4)), D = v0 + v1 + v2
//   triplet A = r0 - r1, Bc = rs0 - rs2 - rs3 + rs5, C = 2 (s0 - 2 s2 + s5), D = v0 - v1 + v2

namespace occ::dft {

using occ::qm::cc::TDKernelGrid;

namespace {

Mat fxc_matrix(const DFTMethod &method, const gto::AOBasis &basis, const occ::numint::MolecularGrid &grid,
               const Mat &Co, const Mat &Cv, const bool triplet, const bool gga) {
  const int no = static_cast<int>(Co.cols()), nv = static_cast<int>(Cv.cols()), n = no * nv;
  const auto &mg = grid.get_molecular_grid_points();
  const Mat3N &pts = mg.points();
  const Vec &wts = mg.weights();
  const size_t npt = wts.size();
  Mat K = Mat::Zero(n, n);
  const size_t block = 256;
  for (size_t l = 0; l < npt; l += block) {
    const int np = static_cast<int>(std::min(block, npt - l));
    const auto g = occ::gto::evaluate_basis(basis, pts.middleCols(l, np), gga ? 1 : 0);
    const Mat po = g.phi * Co, pv = g.phi * Cv;
    Mat dpo[3], dpv[3];
    const Mat *dphi[3] = {&g.phi_x, &g.phi_y, &g.phi_z};
    Vec rho = 2.0 * po.array().square().rowwise().sum();
    Mat grad = Mat::Zero(np, 3);
    if (gga)
      for (int c = 0; c < 3; c++) {
        dpo[c] = *dphi[c] * Co;
        dpv[c] = *dphi[c] * Cv;
        grad.col(c) = 4.0 * (po.array() * dpo[c].array()).rowwise().sum();
      }
    // polarized libxc input at rho_a = rho_b = rho / 2
    std::vector<double> rh(2 * np), sg(3 * np), vr(2 * np), vs(3 * np), r2(3 * np), rs(6 * np), s2(6 * np);
    for (int p = 0; p < np; p++) {
      rh[2 * p] = rh[2 * p + 1] = 0.5 * rho(p);
      const double s = 0.25 * grad.row(p).squaredNorm();
      sg[3 * p] = sg[3 * p + 1] = sg[3 * p + 2] = s;
    }
    Vec Aw = Vec::Zero(np), Bw = Vec::Zero(np), Cw = Vec::Zero(np), Dw = Vec::Zero(np);
    for (const auto &f : method.functionals_polarized) {
      xc_func_type func;
      if (xc_func_init(&func, static_cast<int>(f.id()), XC_POLARIZED) != 0)
        throw std::runtime_error("TDDFT kernel: libxc cannot initialise " + f.name());
      const int fam = func.info->family;
      if (fam == XC_FAMILY_LDA)
        xc_lda_fxc(&func, np, rh.data(), r2.data());
      else if (fam == XC_FAMILY_GGA || fam == XC_FAMILY_HYB_GGA) {
        xc_gga_vxc(&func, np, rh.data(), sg.data(), vr.data(), vs.data());
        xc_gga_fxc(&func, np, rh.data(), sg.data(), r2.data(), rs.data(), s2.data());
      }
      else {
        xc_func_end(&func);
        throw std::runtime_error("TDDFT kernel: " + f.name() + " is a meta-GGA, whose kernel is not implemented");
      }
      const double sc = f.scale_factor();
      const bool isg = fam != XC_FAMILY_LDA;
      for (int p = 0; p < np; p++) {
        if (rho(p) < 1e-10)
          continue;
        const double *R = &r2[3 * p];
        Aw(p) += sc * (triplet ? R[0] - R[1] : R[0] + R[1]);
        if (!isg)
          continue;
        const double *X = &rs[6 * p], *S = &s2[6 * p], *V = &vs[3 * p];
        Bw(p) += sc * (triplet ? X[0] - X[2] - X[3] + X[5] : X[0] + X[1] + X[2] + X[3] + X[4] + X[5]);
        Cw(p) += sc * (triplet ? 2.0 * (S[0] - 2.0 * S[2] + S[5]) : 2.0 * (S[0] + S[3] + S[5] + 2.0 * (S[1] + S[2] + S[4])));
        Dw(p) += sc * (triplet ? V[0] - V[1] + V[2] : V[0] + V[1] + V[2]);
      }
      xc_func_end(&func);
    }
    const Vec w = wts.segment(l, np);
    Mat T(np, n), U, G[3];
    for (int i = 0; i < no; i++)
      T.middleCols(i * nv, nv) = pv.array().colwise() * po.col(i).array();
    K.noalias() += T.transpose() * (w.cwiseProduct(Aw)).asDiagonal() * T;
    if (gga) {
      U = Mat::Zero(np, n);
      for (int c = 0; c < 3; c++) {
        G[c] = Mat(np, n);
        for (int i = 0; i < no; i++)
          G[c].middleCols(i * nv, nv) = dpv[c].array().colwise() * po.col(i).array() + pv.array().colwise() * dpo[c].col(i).array();
        U += (0.5 * grad.col(c)).asDiagonal() * G[c];
      }
      const Mat WB = (w.cwiseProduct(Bw)).asDiagonal() * U;
      K.noalias() += T.transpose() * WB + WB.transpose() * T;
      K.noalias() += U.transpose() * (w.cwiseProduct(Cw)).asDiagonal() * U;
      for (int c = 0; c < 3; c++)
        K.noalias() += G[c].transpose() * (w.cwiseProduct(Dw)).asDiagonal() * G[c];
    }
  }
  return 0.5 * (K + K.transpose());
}

// The kernel as products for the iterative solvers: the general spin-polarized second variation K[d, t] of
// E_xc[rho_a, rho_b, s_aa, s_ab, s_bb] at the ground state (rho_a, rho_b), for a trial pair t = (t_a, t_b), as AO
// matrices F_s with K[d, t] = sum_s <d_s|F_s>: F_s = int w [p_s chi chi + V_s . grad(chi chi)] with
//   p_s = sum_u r2_su t_u + sum_c rs_s,c D_c,  Q_c = sum_u t_u rs_u,c + sum_c' s2_cc' D_c',
//   V_a = 2 Q_aa g_a + Q_ab g_b + 2 vs_aa grad t_a + vs_ab grad t_b (b alike),
// D_aa = 2 g_a . grad t_a, D_ab = g_a . grad t_b + g_b . grad t_a, D_bb = 2 g_b . grad t_b, g_s = grad rho_s.
// Meta-GGA adds the kinetic-energy densities, tau_s = 1/2 sum D_s grad chi . grad chi and their trial u_s alike:
// p_s += sum_u rt_s,u u_u, Q_c += sum_u st_c,u u_u, and F_s += int w R_s 1/2 grad chi . grad chi with
// R_s = sum_u rt_u,s t_u + sum_c st_c,s D_c + sum_u tt_su u_u (libxc's v2rhotau, v2sigmatau, v2tau2; no laplacian).
// The basis is evaluated on the grid once, in batches of 128 points with the functions below the screen dropped.
struct FxcProducts {
  DFTMethod method;
  gto::AOBasis basis;
  std::shared_ptr<occ::numint::MolecularGrid> grid;
  std::shared_ptr<TDKernelGrid> settings;
  bool gga{false}, mgga{false};
  struct Batch {
    std::vector<int> pts;
    Mat3N xyz;
    int np{0};
    std::vector<int> idx;
    Mat phi, dphi[3];
    Vec w, r2[3], rs[6], s2[6], vs[3], ga[3], gb[3], rt[4], st[6], tt[3];
  };
  std::vector<Batch> batches;
  Mat D0a, D0b;
  bool cached{false};

  void evaluate(Batch &b) const {
    const auto g = occ::gto::evaluate_basis(basis, b.xyz, gga ? 1 : 0);
    if (b.idx.empty()) {
      const double thr = settings->screen;
      for (int m = 0; m < g.phi.cols(); m++) {
        double mx = g.phi.col(m).cwiseAbs().maxCoeff();
        if (gga)
          mx = std::max({mx, g.phi_x.col(m).cwiseAbs().maxCoeff(), g.phi_y.col(m).cwiseAbs().maxCoeff(),
                         g.phi_z.col(m).cwiseAbs().maxCoeff()});
        if (mx >= thr)
          b.idx.push_back(m);
      }
    }
    const int nb = static_cast<int>(b.idx.size());
    const Mat *src[4] = {&g.phi, &g.phi_x, &g.phi_y, &g.phi_z};
    Mat *dst[4] = {&b.phi, &b.dphi[0], &b.dphi[1], &b.dphi[2]};
    for (int c = 0; c < (gga ? 4 : 1); c++) {
      dst[c]->resize(b.np, nb);
      for (int m = 0; m < nb; m++)
        dst[c]->col(m) = src[c]->col(b.idx[m]);
    }
  }
  static Mat sub(const Mat &M, const std::vector<int> &idx) {
    const int nb = static_cast<int>(idx.size());
    Mat S(nb, nb);
    for (int j = 0; j < nb; j++)
      for (int i = 0; i < nb; i++)
        S(i, j) = M(idx[i], idx[j]);
    return S;
  }
  // the grid in spatially compact batches: points ordered along a Morton curve of settings->cell cells and cut every
  // settings->batch points, so that a batch spans a small box and the screen drops most functions. Points where the
  // ground-state density is below settings->rho_cut (the kernel is zero there) are left out. The basis on the batches
  // is evaluated once and kept when it fits in cache_mb
  void make_batches(const std::vector<int> &pts) {
    const auto &mg = grid->get_molecular_grid_points();
    const Mat3N &P = mg.points();
    const int npt = static_cast<int>(pts.size()), block = std::max(16, settings->batch);
    batches.clear();
    for (int l = 0; l < npt; l += block) {
      Batch b;
      b.np = std::min(block, npt - l);
      b.pts.assign(pts.begin() + l, pts.begin() + l + b.np);
      b.xyz.resize(3, b.np);
      b.w.resize(b.np);
      for (int p = 0; p < b.np; p++) {
        b.xyz.col(p) = P.col(b.pts[p]);
        b.w(p) = mg.weights()(b.pts[p]);
      }
      batches.push_back(std::move(b));
    }
  }
  void build_batches(const Mat &Da, const Mat &Db) {
    const auto &mg = grid->get_molecular_grid_points();
    const Mat3N &P = mg.points();
    const int npt = static_cast<int>(mg.weights().size());
    const Vec lo = P.rowwise().minCoeff();
    const double cell = settings->cell > 0.0 ? settings->cell : 1.0;
    std::vector<uint64_t> key(npt);
    for (int p = 0; p < npt; p++) {
      uint64_t k = 0;
      for (int c = 0; c < 3; c++) {
        const uint64_t v = static_cast<uint64_t>(std::min(1048575.0, std::floor((P(c, p) - lo(c)) / cell)));
        for (int bit = 0; bit < 20; bit++)
          k |= ((v >> bit) & 1ULL) << (3 * bit + c);
      }
      key[p] = k;
    }
    std::vector<int> order(npt);
    for (int p = 0; p < npt; p++)
      order[p] = p;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return key[a] < key[b]; });
    if (settings->rho_cut > 0.0) {
      make_batches(order);
      std::vector<char> keep(npt, 1);
#pragma omp parallel for schedule(dynamic)
      for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
        Batch &b = batches[bi];
        const auto g = occ::gto::evaluate_basis(basis, b.xyz, 0);
        const Vec rho = (g.phi * (Da + Db)).cwiseProduct(g.phi).rowwise().sum();
        for (int p = 0; p < b.np; p++)
          keep[b.pts[p]] = rho(p) >= settings->rho_cut;
      }
      std::vector<int> kept;
      for (int p : order)
        if (keep[p])
          kept.push_back(p);
      order.swap(kept);
    }
    make_batches(order);
    size_t kept = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : kept)
    for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
      evaluate(batches[bi]);
      kept += batches[bi].idx.size() * static_cast<size_t>(batches[bi].np);
    }
    settings->points = order.size();
    settings->function_points = kept;
    cached = settings->cache && kept * (gga ? 4 : 1) * sizeof(double) <= settings->cache_mb * size_t(1024) * 1024;
    if (!cached)
      for (Batch &b : batches) {
        b.phi.resize(0, 0);
        for (int c = 0; c < 3; c++)
          b.dphi[c].resize(0, 0);
      }
  }
  // ground-state densities, gradients and libxc's derivatives per batch; the basis is not evaluated again
  void setup(const Mat &Da, const Mat &Db) {
    D0a = Da;
    D0b = Db;
    if (batches.empty())
      build_batches(Da, Db);
#pragma omp parallel for schedule(dynamic)
    for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
      Batch &b = batches[bi];
      if (!cached)
        evaluate(b);
      const int np = b.np;
      const Mat Pa = b.phi * sub(Da, b.idx), Pb = b.phi * sub(Db, b.idx);
      const Vec ra = Pa.cwiseProduct(b.phi).rowwise().sum(), rb = Pb.cwiseProduct(b.phi).rowwise().sum();
      for (int c = 0; c < 3; c++) {
        b.ga[c] = gga ? Vec(2.0 * Pa.cwiseProduct(b.dphi[c]).rowwise().sum()) : Vec::Zero(np);
        b.gb[c] = gga ? Vec(2.0 * Pb.cwiseProduct(b.dphi[c]).rowwise().sum()) : Vec::Zero(np);
      }
      std::vector<double> rh(2 * np), sg(3 * np), vr(2 * np), vs(3 * np), r2(3 * np), rs(6 * np), s2(6 * np);
      std::vector<double> lp(2 * np, 0.0), ta(2 * np, 0.0), vl(2 * np), vt(2 * np), rl(4 * np), rt(4 * np), sl(6 * np),
          st(6 * np), ll(3 * np), lt(4 * np), tt(3 * np);
      if (mgga) {
        Vec tA = Vec::Zero(np), tB = Vec::Zero(np);
        const Mat SA = sub(Da, b.idx), SB = sub(Db, b.idx);
        for (int c = 0; c < 3; c++) {
          tA += 0.5 * (b.dphi[c] * SA).cwiseProduct(b.dphi[c]).rowwise().sum();
          tB += 0.5 * (b.dphi[c] * SB).cwiseProduct(b.dphi[c]).rowwise().sum();
        }
        for (int p = 0; p < np; p++) {
          ta[2 * p] = tA(p);
          ta[2 * p + 1] = tB(p);
        }
      }
      for (int p = 0; p < np; p++) {
        rh[2 * p] = ra(p);
        rh[2 * p + 1] = rb(p);
        double aa = 0, ab = 0, bb = 0;
        for (int c = 0; c < 3; c++) {
          aa += b.ga[c](p) * b.ga[c](p);
          ab += b.ga[c](p) * b.gb[c](p);
          bb += b.gb[c](p) * b.gb[c](p);
        }
        sg[3 * p] = aa;
        sg[3 * p + 1] = ab;
        sg[3 * p + 2] = bb;
      }
      for (int c = 0; c < 3; c++)
        b.r2[c] = b.vs[c] = Vec::Zero(np);
      for (int c = 0; c < 6; c++)
        b.rs[c] = b.s2[c] = b.st[c] = Vec::Zero(np);
      for (int c = 0; c < 4; c++)
        b.rt[c] = Vec::Zero(np);
      for (int c = 0; c < 3; c++)
        b.tt[c] = Vec::Zero(np);
      for (const auto &f : method.functionals_polarized) {
        xc_func_type func;
        if (xc_func_init(&func, static_cast<int>(f.id()), XC_POLARIZED) != 0)
          throw std::runtime_error("TDDFT kernel: libxc cannot initialise " + f.name());
        const int fam = func.info->family;
        const bool isg = fam != XC_FAMILY_LDA, ism = fam == XC_FAMILY_MGGA || fam == XC_FAMILY_HYB_MGGA;
        if (ism && (func.info->flags & XC_FLAGS_NEEDS_LAPLACIAN)) {
          xc_func_end(&func);
          throw std::runtime_error("TDDFT kernel: " + f.name() + " needs the laplacian, whose kernel is not implemented");
        }
        if (ism) {
          xc_mgga_vxc(&func, np, rh.data(), sg.data(), lp.data(), ta.data(), vr.data(), vs.data(), vl.data(), vt.data());
          xc_mgga_fxc(&func, np, rh.data(), sg.data(), lp.data(), ta.data(), r2.data(), rs.data(), rl.data(), rt.data(),
                      s2.data(), sl.data(), st.data(), ll.data(), lt.data(), tt.data());
        }
        else if (isg) {
          xc_gga_vxc(&func, np, rh.data(), sg.data(), vr.data(), vs.data());
          xc_gga_fxc(&func, np, rh.data(), sg.data(), r2.data(), rs.data(), s2.data());
        }
        else
          xc_lda_fxc(&func, np, rh.data(), r2.data());
        xc_func_end(&func);
        const double sc = f.scale_factor();
        for (int p = 0; p < np; p++) {
          if (ra(p) + rb(p) < 1e-10)
            continue;
          for (int c = 0; c < 3; c++)
            b.r2[c](p) += sc * r2[3 * p + c];
          if (!isg)
            continue;
          for (int c = 0; c < 3; c++)
            b.vs[c](p) += sc * vs[3 * p + c];
          for (int c = 0; c < 6; c++) {
            b.rs[c](p) += sc * rs[6 * p + c];
            b.s2[c](p) += sc * s2[6 * p + c];
          }
          if (!ism)
            continue;
          for (int c = 0; c < 4; c++)
            b.rt[c](p) += sc * rt[4 * p + c];
          for (int c = 0; c < 6; c++)
            b.st[c](p) += sc * st[6 * p + c];
          for (int c = 0; c < 3; c++)
            b.tt[c](p) += sc * tt[3 * p + c];
        }
      }
      if (!cached) {
        b.phi.resize(0, 0);
        for (int c = 0; c < 3; c++)
          b.dphi[c].resize(0, 0);
      }
    }
  }
  // t = sum_j X_pj phi_pj and, for a GGA, gt_c = 2 sum_j X_pj dphi_c,pj, in one pass over the column-major X block
  void contract(const double *X, const Batch &b, const int np, const int nb, Vec &t, Vec *gt) const {
    t = Vec::Zero(np);
    for (int c = 0; c < 3 && gga; c++)
      gt[c] = Vec::Zero(np);
    double *pt = t.data();
    for (int j = 0; j < nb; j++) {
      const double *x = X + static_cast<size_t>(j) * np, *ph = b.phi.data() + static_cast<size_t>(j) * np;
      if (!gga) {
        for (int p = 0; p < np; p++)
          pt[p] += x[p] * ph[p];
        continue;
      }
      const double *dx = b.dphi[0].data() + static_cast<size_t>(j) * np, *dy = b.dphi[1].data() + static_cast<size_t>(j) * np,
                   *dz = b.dphi[2].data() + static_cast<size_t>(j) * np;
      double *g0 = gt[0].data(), *g1 = gt[1].data(), *g2 = gt[2].data();
      for (int p = 0; p < np; p++) {
        pt[p] += x[p] * ph[p];
        g0[p] += x[p] * dx[p];
        g1[p] += x[p] * dy[p];
        g2[p] += x[p] * dz[p];
      }
    }
    for (int c = 0; c < 3 && gga; c++)
      gt[c] *= 2.0;
  }
  // M_pj = a_p phi_pj + sum_c v_c,p dphi_c,pj into the column-major block M (weights already in a and v)
  void assemble(double *M, const Batch &b, const int np, const int nb, const Vec &a, const Vec *v) const {
    for (int j = 0; j < nb; j++) {
      double *m = M + static_cast<size_t>(j) * np;
      const double *ph = b.phi.data() + static_cast<size_t>(j) * np;
      if (!v) {
        for (int p = 0; p < np; p++)
          m[p] = a[p] * ph[p];
        continue;
      }
      const double *dx = b.dphi[0].data() + static_cast<size_t>(j) * np, *dy = b.dphi[1].data() + static_cast<size_t>(j) * np,
                   *dz = b.dphi[2].data() + static_cast<size_t>(j) * np, *v0 = v[0].data(), *v1 = v[1].data(), *v2 = v[2].data();
      for (int p = 0; p < np; p++)
        m[p] = a[p] * ph[p] + v0[p] * dx[p] + v1[p] * dy[p] + v2[p] * dz[p];
    }
  }
  // C = op(A) B: MKL's dgemm where the consumer links it (OCC_DENSITY_CBLAS), serial inside the batch loop
  static void mm(const Mat &A, const bool ta, const Mat &B, Mat &C) {
    const int m = static_cast<int>(ta ? A.cols() : A.rows()), k = static_cast<int>(ta ? A.rows() : A.cols());
    C.resize(m, B.cols());
#ifdef OCC_DENSITY_CBLAS
    cblas_dgemm(102, ta ? 112 : 111, 111, m, static_cast<int>(B.cols()), k, 1.0, A.data(), static_cast<int>(A.rows()),
                B.data(), static_cast<int>(B.rows()), 0.0, C.data(), m);
#else
    if (ta)
      C.noalias() = A.transpose() * B;
    else
      C.noalias() = A * B;
#endif
  }
  // F_a, F_b for every trial pair (Ta[k], Tb[k]), symmetric AO matrices. Per batch all trials of a chunk go through one
  // GEMM each way (phi [T_1 .. T_m] and phi^T [w M_1 .. w M_m]); chunks keep the per-thread accumulators within 1 GB.
  // Closed shell (D0a = D0b) with t_b = +-t_a: F_b = +-F_a, only F_a is integrated
  void apply(const std::vector<Mat> &Ta, const std::vector<Mat> &Tb, std::vector<Mat> &Fa, std::vector<Mat> &Fb) {
    const int nbf = static_cast<int>(D0a.rows()), nk = static_cast<int>(Ta.size());
    Fa.assign(nk, Mat::Zero(nbf, nbf));
    Fb.assign(nk, Mat::Zero(nbf, nbf));
    std::vector<int> sym(nk, 0);
    const bool closed = D0a == D0b;
    bool allsym = true;
    for (int k = 0; k < nk; k++) {
      sym[k] = !closed ? 0 : (Tb[k] == Ta[k] ? 1 : (Tb[k] == -Ta[k] ? -1 : 0));
      allsym = allsym && sym[k] != 0;
    }
#ifdef _OPENMP
    const size_t nthr = static_cast<size_t>(omp_get_max_threads());
#else
    const size_t nthr = 1;
#endif
    const size_t per = static_cast<size_t>(nbf) * nbf * sizeof(double) * (allsym ? 1 : 2) * nthr;
    const int chunk = std::max(1, std::min(nk, static_cast<int>((size_t(1) << 30) / std::max<size_t>(per, 1))));
    for (int k0 = 0; k0 < nk; k0 += chunk)
      apply_chunk(Ta, Tb, sym, k0, std::min(nk, k0 + chunk), allsym, Fa, Fb);
    for (int k = 0; k < nk; k++)
      if (sym[k] != 0)
        Fb[k] = sym[k] * Fa[k];
  }
  void apply_chunk(const std::vector<Mat> &Ta, const std::vector<Mat> &Tb, const std::vector<int> &sym, const int k0,
                   const int k1, const bool allsym, std::vector<Mat> &Fa, std::vector<Mat> &Fb) {
    const int nbf = static_cast<int>(D0a.rows()), m = k1 - k0;
#pragma omp parallel
    {
      std::vector<Mat> fa(m, Mat::Zero(nbf, nbf)), fb(allsym ? 0 : m, Mat::Zero(nbf, nbf));
      Batch tmp;
      Mat TA, TB, XA, XB, MA, MB, GA, GB, YA[3], YB[3], Z, S;
#pragma omp for schedule(dynamic)
      for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
        const Batch &b0 = batches[bi];
        const Batch *bp = &b0;
        if (!cached) {
          tmp.xyz = b0.xyz;
          tmp.np = b0.np;
          tmp.idx = b0.idx;
          evaluate(tmp);
          bp = &tmp;
        }
        const Batch &b = *bp;
        const int np = b.np, nb = static_cast<int>(b0.idx.size());
        if (nb == 0)
          continue;
        TA.resize(nb, static_cast<Eigen::Index>(nb) * m);
        for (int k = 0; k < m; k++)
          TA.middleCols(k * nb, nb) = sub(Ta[k0 + k], b0.idx);
        if (!allsym) {
          TB.resize(nb, static_cast<Eigen::Index>(nb) * m);
          for (int k = 0; k < m; k++)
            TB.middleCols(k * nb, nb) = sym[k0 + k] != 0 ? Mat(sym[k0 + k] * TA.middleCols(k * nb, nb)) : sub(Tb[k0 + k], b0.idx);
        }
        mm(b.phi, false, TA, XA);
        if (!allsym)
          mm(b.phi, false, TB, XB);
        if (mgga)
          for (int c = 0; c < 3; c++) {
            mm(b.dphi[c], false, TA, YA[c]);
            if (!allsym)
              mm(b.dphi[c], false, TB, YB[c]);
          }
        MA.resize(np, static_cast<Eigen::Index>(nb) * m);
        if (!allsym)
          MB.setZero(np, static_cast<Eigen::Index>(nb) * m);
        Mat RAw = Mat::Zero(np, m), RBw = Mat::Zero(np, m);
        for (int k = 0; k < m; k++) {
          const int s = sym[k0 + k];
          // one pass over each X block for the trial density and its gradient
          Vec ta, tb, gta[3], gtb[3];
          contract(XA.data() + static_cast<size_t>(k) * nb * np, b, np, nb, ta, gta);
          if (allsym) {
            tb = s * ta;
            for (int c = 0; c < 3; c++)
              gtb[c] = s * gta[c];
          }
          else
            contract(XB.data() + static_cast<size_t>(k) * nb * np, b, np, nb, tb, gtb);
          Vec pa = b0.r2[0].cwiseProduct(ta) + b0.r2[1].cwiseProduct(tb);
          Vec pb = b0.r2[1].cwiseProduct(ta) + b0.r2[2].cwiseProduct(tb);
          Vec Ra, Rb;
          if (gga) {
            Vec Daa = Vec::Zero(np), Dab = Vec::Zero(np), Dbb = Vec::Zero(np);
            for (int c = 0; c < 3; c++) {
              Daa += 2.0 * b0.ga[c].cwiseProduct(gta[c]);
              Dab += b0.ga[c].cwiseProduct(gtb[c]) + b0.gb[c].cwiseProduct(gta[c]);
              Dbb += 2.0 * b0.gb[c].cwiseProduct(gtb[c]);
            }
            const Vec *R = b0.rs, *SS = b0.s2;
            pa += R[0].cwiseProduct(Daa) + R[1].cwiseProduct(Dab) + R[2].cwiseProduct(Dbb);
            pb += R[3].cwiseProduct(Daa) + R[4].cwiseProduct(Dab) + R[5].cwiseProduct(Dbb);
            Vec Qaa = R[0].cwiseProduct(ta) + R[3].cwiseProduct(tb) + SS[0].cwiseProduct(Daa) + SS[1].cwiseProduct(Dab) + SS[2].cwiseProduct(Dbb);
            Vec Qab = R[1].cwiseProduct(ta) + R[4].cwiseProduct(tb) + SS[1].cwiseProduct(Daa) + SS[3].cwiseProduct(Dab) + SS[4].cwiseProduct(Dbb);
            Vec Qbb = R[2].cwiseProduct(ta) + R[5].cwiseProduct(tb) + SS[2].cwiseProduct(Daa) + SS[4].cwiseProduct(Dab) + SS[5].cwiseProduct(Dbb);
            if (mgga) {
              Vec ua = Vec::Zero(np), ub = Vec::Zero(np);
              for (int c = 0; c < 3; c++) {
                ua += 0.5 * YA[c].middleCols(k * nb, nb).cwiseProduct(b.dphi[c]).rowwise().sum();
                if (!allsym)
                  ub += 0.5 * YB[c].middleCols(k * nb, nb).cwiseProduct(b.dphi[c]).rowwise().sum();
              }
              if (allsym)
                ub = s * ua;
              const Vec *RT = b0.rt, *ST = b0.st, *TT = b0.tt;
              pa += RT[0].cwiseProduct(ua) + RT[1].cwiseProduct(ub);
              pb += RT[2].cwiseProduct(ua) + RT[3].cwiseProduct(ub);
              Qaa += ST[0].cwiseProduct(ua) + ST[1].cwiseProduct(ub);
              Qab += ST[2].cwiseProduct(ua) + ST[3].cwiseProduct(ub);
              Qbb += ST[4].cwiseProduct(ua) + ST[5].cwiseProduct(ub);
              Ra = RT[0].cwiseProduct(ta) + RT[2].cwiseProduct(tb) + ST[0].cwiseProduct(Daa) + ST[2].cwiseProduct(Dab) + ST[4].cwiseProduct(Dbb) + TT[0].cwiseProduct(ua) + TT[1].cwiseProduct(ub);
              Rb = RT[1].cwiseProduct(ta) + RT[3].cwiseProduct(tb) + ST[1].cwiseProduct(Daa) + ST[3].cwiseProduct(Dab) + ST[5].cwiseProduct(Dbb) + TT[1].cwiseProduct(ua) + TT[2].cwiseProduct(ub);
            }
            Vec Va[3], Vb[3];
            for (int c = 0; c < 3; c++) {
              Va[c] = b0.w.cwiseProduct(2.0 * Qaa.cwiseProduct(b0.ga[c]) + Qab.cwiseProduct(b0.gb[c]) + 2.0 * b0.vs[0].cwiseProduct(gta[c]) + b0.vs[1].cwiseProduct(gtb[c]));
              if (s == 0)
                Vb[c] = b0.w.cwiseProduct(2.0 * Qbb.cwiseProduct(b0.gb[c]) + Qab.cwiseProduct(b0.ga[c]) + 2.0 * b0.vs[2].cwiseProduct(gtb[c]) + b0.vs[1].cwiseProduct(gta[c]));
            }
            assemble(MA.data() + static_cast<size_t>(k) * nb * np, b, np, nb, Vec(0.5 * b0.w.cwiseProduct(pa)), Va);
            if (s == 0)
              assemble(MB.data() + static_cast<size_t>(k) * nb * np, b, np, nb, Vec(0.5 * b0.w.cwiseProduct(pb)), Vb);
          }
          else {
            assemble(MA.data() + static_cast<size_t>(k) * nb * np, b, np, nb, Vec(0.5 * b0.w.cwiseProduct(pa)), nullptr);
            if (s == 0)
              assemble(MB.data() + static_cast<size_t>(k) * nb * np, b, np, nb, Vec(0.5 * b0.w.cwiseProduct(pb)), nullptr);
          }
          if (mgga) {
            RAw.col(k) = b0.w.cwiseProduct(Ra);
            if (s == 0)
              RBw.col(k) = b0.w.cwiseProduct(Rb);
          }
        }
        mm(b.phi, true, MA, GA);
        if (!allsym)
          mm(b.phi, true, MB, GB);
        // the tau vertex, symmetric: 1/4 of it here, as G enters as G + G^T
        if (mgga)
          for (int c = 0; c < 3; c++)
            for (int side = 0; side < (allsym ? 1 : 2); side++) {
              const Mat &Rw = side == 0 ? RAw : RBw;
              Z.resize(np, static_cast<Eigen::Index>(nb) * m);
              for (int k = 0; k < m; k++)
                Z.middleCols(k * nb, nb) = Rw.col(k).asDiagonal() * b.dphi[c];
              Mat Gt;
              mm(b.dphi[c], true, Z, Gt);
              (side == 0 ? GA : GB) += 0.25 * Gt;
            }
        for (int side = 0; side < (allsym ? 1 : 2); side++)
          for (int k = 0; k < m; k++) {
            if (side == 1 && sym[k0 + k] != 0)
              continue;
            const auto G = (side == 0 ? GA : GB).middleCols(k * nb, nb);
            S = G + G.transpose();
            Mat &f = side == 0 ? fa[k] : fb[k];
            for (int j = 0; j < nb; j++) {
              double *col = f.col(b0.idx[j]).data();
              for (int i = 0; i < nb; i++)
                col[b0.idx[i]] += S(i, j);
            }
          }
      }
#pragma omp critical
      for (int k = 0; k < m; k++) {
        Fa[k0 + k] += fa[k];
        if (!allsym)
          Fb[k0 + k] += fb[k];
      }
    }
  }
};

} // namespace

occ::qm::cc::TDKernel td_kernel(const std::string &method, const gto::AOBasis &basis,
                                const occ::numint::GridSettings &grid) {
  occ::qm::cc::TDKernel k;
  k.name = method;
  if (method.empty() || method == "hf" || method == "rhf")
    return k;
  DFTMethod m = get_dft_method(method);
  const auto rs = m.range_separated_parameters();
  k.exchange_factor = m.exchange_factor();
  // libxc's cam coefficients: alpha K + beta K_sr = (alpha + beta) K - beta K_erf, as occ's SCF builds it
  if (rs.omega != 0.0) {
    k.exchange_factor = rs.alpha + rs.beta;
    k.lr_factor = -rs.beta;
    k.lr_omega = rs.omega;
  }
  bool gga = false, mgga = false;
  for (const auto &f : m.functionals_polarized) {
    const auto fam = f.family();
    mgga = mgga || fam == DensityFunctional::MGGA || fam == DensityFunctional::HMGGA;
    gga = gga || mgga || fam == DensityFunctional::GGA || fam == DensityFunctional::HGGA;
  }
  auto g = std::make_shared<occ::numint::MolecularGrid>(basis, grid);
  k.grid = std::make_shared<TDKernelGrid>();
  g->populate_molecular_grid_points();
  // the kernel of the last orbitals per spin case, so TDA and RPA on the same reference share one grid pass
  struct Memo {
    Mat Co, Cv, K[2];
  };
  auto memo = std::make_shared<Memo>();
  auto prod = std::make_shared<FxcProducts>();
  prod->method = m;
  prod->basis = basis;
  prod->grid = g;
  prod->settings = k.grid;
  prod->gga = gga;
  prod->mgga = mgga;
  k.fxc_ao = [prod](const Mat &D0a, const Mat &D0b, const std::vector<Mat> &Ta, const std::vector<Mat> &Tb,
                    std::vector<Mat> &Fa, std::vector<Mat> &Fb) {
    const auto t0 = std::chrono::steady_clock::now();
    if (prod->D0a.size() != D0a.size() || prod->D0a != D0a || prod->D0b != D0b)
      prod->setup(D0a, D0b);
    prod->apply(Ta, Tb, Fa, Fb);
    prod->settings->seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
  // meta-GGA: products only, the dense kernel has no tau terms
  if (mgga)
    return k;
  k.fxc = [m, basis, g, gga, memo](const Mat &Co, const Mat &Cv, const bool triplet) {
    if (memo->Co.size() != Co.size() || memo->Cv.size() != Cv.size() || memo->Co != Co || memo->Cv != Cv) {
      memo->Co = Co;
      memo->Cv = Cv;
      memo->K[0].resize(0, 0);
      memo->K[1].resize(0, 0);
    }
    Mat &K = memo->K[triplet ? 1 : 0];
    if (K.size() == 0)
      K = fxc_matrix(m, basis, *g, Co, Cv, triplet, gga);
    return K;
  };
  return k;
}

} // namespace occ::dft
