#include <Eigen/Eigenvalues>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <occ/core/log.h>
#include <occ/qm/cc/tddft.h>
#include <occ/qm/cc/thc.h>
#include <occ/qm/integral_engine.h>
#include <occ/qm/integral_engine_df.h>
#include <stdexcept>

// Linear response (Casida) in the spin-adapted closed-shell form, with
// d_ia = e_a - e_i and c_x the exact-exchange fraction:
//   singlet A = d + 2 (ia|jb) - c_x (ij|ab) + f^S,  B = 2 (ia|jb) - c_x (ib|ja) + f^S
//   triplet A = d            - c_x (ij|ab) + f^T,  B =            - c_x (ib|ja) + f^T
// TDA solves A X = w X; RPA (A - B)(A + B)(X + Y) = w^2 (X + Y) through the
// symmetric T (A + B) T Z = w^2 Z, T = (A - B)^(1/2), X + Y = T Z / sqrt(w),
// X - Y = sqrt(w) T^-1 Z, so that sum X^2 - Y^2 = |Z|^2 = 1.

namespace occ::qm::cc {

using T4 = Eigen::Tensor<double, 4>;

namespace {
// the kernel's exact exchange of non-symmetric AO densities, c_x K[T] + c_lr K_erf[T] (range-separated hybrids:
// c_x = alpha + beta on 1/r, c_lr = -beta on erf(omega r) / r), and J[T]; the erf engine shares the 1/r Schwarz bound
struct ExchangeBuilder {
  std::shared_ptr<IntegralEngine> full, lr;
  std::shared_ptr<IntegralEngineDF> df;
  std::shared_ptr<NonsymmetricERIStore> store, store_lr;
  size_t store_bytes{0};
  Mat schwarz;
  double cx{0.0}, clr{0.0};
  // reuse: the builder serves many products, so the integrals are kept in memory (up to the kernel's eri_store_mb)
  ExchangeBuilder(const gto::AOBasis &basis, const TDKernel &k, const bool reuse = true)
      : store_bytes(reuse ? k.eri_store_mb * size_t(1024) * 1024 : 0), cx(k.exchange_factor), clr(k.lr_factor) {
    if (store_bytes > 0) {
      store = std::make_shared<NonsymmetricERIStore>();
      store_lr = std::make_shared<NonsymmetricERIStore>();
    }
    full = std::make_shared<IntegralEngine>(basis);
    full->set_precision(k.eri_precision);
    schwarz = full->schwarz();
    if (clr != 0.0) {
      lr = std::make_shared<IntegralEngine>(basis);
      lr->set_precision(k.eri_precision);
      lr->set_range_separated_omega(k.lr_omega);
    }
    if (!k.jfit.empty()) {
      gto::AOBasis aux = gto::AOBasis::load(basis.atoms(), k.jfit);
      aux.set_pure(basis.is_pure());
      df = std::make_shared<IntegralEngineDF>(basis.atoms(), basis.shells(), aux.shells());
      df->set_integral_policy(IntegralEngineDF::Policy::Stored);
    }
  }
  bool exchange() const { return cx != 0.0 || clr != 0.0; }
  std::vector<JKPair> operator()(const std::vector<Mat> &T, const bool with_k = true) const {
    std::vector<JKPair> jk;
    if (df && (!with_k || !exchange()))
      jk.assign(T.size(), JKPair{});
    else
      jk = full->coulomb_and_exchange_nonsymmetric(T, schwarz, with_k && exchange(), store.get(), store_bytes);
    // RI-J: the restricted DF Coulomb of the symmetric part gives 2 J
    if (df)
      for (size_t k = 0; k < T.size(); k++) {
        MolecularOrbitals mo;
        mo.kind = SpinorbitalKind::Restricted;
        mo.D = 0.5 * (T[k] + T[k].transpose());
        jk[k].J = 0.5 * df->coulomb(mo);
        if (jk[k].K.size() == 0)
          jk[k].K = Mat::Zero(T[k].rows(), T[k].cols());
      }
    if (!with_k || !exchange())
      return jk;
    for (JKPair &p : jk)
      p.K *= cx;
    if (clr != 0.0) {
      const std::vector<JKPair> l = lr->coulomb_and_exchange_nonsymmetric(T, schwarz, true, store_lr.get(), store_bytes);
      for (size_t k = 0; k < T.size(); k++)
        jk[k].K += clr * l[k].K;
    }
    return jk;
  }
};
} // namespace

Mat td_difference_density(const TDRoot &r, const int no, const int nmo) {
  Mat d = Mat::Zero(nmo, nmo);
  const int nv = static_cast<int>(r.X.cols());
  d.block(no, no, nv, nv) = r.X.transpose() * r.X + r.Y.transpose() * r.Y;
  d.block(0, 0, no, no) = -(r.X * r.X.transpose() + r.Y * r.Y.transpose());
  return d;
}

Mat td_transition_density(const TDRoot &r, const Mat &Co, const Mat &Cv) {
  return std::sqrt(2.0) * Co * (r.X + r.Y) * Cv.transpose();
}

void td_davidson(const TDProducts &P, int nroots, const bool tda, const double tol, const int max_iter, Vec &omega,
                 Mat &XpY, Mat &XmY, TDSolverInfo &info) {
  const auto t_start = std::chrono::steady_clock::now();
  const int n = static_cast<int>(P.diag.size());
  nroots = std::min(std::max(1, nroots), n);
  const int nsolve = std::min(n, nroots + 3);
  // the subspace and its two products within 2 GB
  const int maxsub = std::min({n, std::max(48, 20 * nsolve),
                               std::max(4 * nsolve, static_cast<int>((size_t(2) << 30) / (3 * sizeof(double) * static_cast<size_t>(n))))});
  Mat V(n, 0), Sp(n, 0), Sm(n, 0);
  // orthonormalised against V (twice), their products appended
  auto add = [&](const Mat &C) {
    Mat N(n, 0);
    for (int k = 0; k < C.cols(); k++) {
      Vec v = C.col(k);
      const double n0 = v.norm();
      if (n0 == 0.0)
        continue;
      v /= n0;
      for (int pass = 0; pass < 2; pass++) {
        v -= V * (V.transpose() * v);
        v -= N * (N.transpose() * v);
      }
      const double nv = v.norm();
      if (nv < 1e-6)
        continue;
      N.conservativeResize(n, N.cols() + 1);
      N.col(N.cols() - 1) = v / nv;
    }
    if (N.cols() == 0)
      return 0;
    Mat ApB, AmB;
    const auto t0 = std::chrono::steady_clock::now();
    P.apply(N, ApB, AmB);
    info.seconds_products += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    info.products += static_cast<int>(N.cols());
    ApB += P.diag.asDiagonal() * N;
    AmB += P.diag.asDiagonal() * N;
    const int m = static_cast<int>(V.cols()), a = static_cast<int>(N.cols());
    V.conservativeResize(n, m + a);
    Sp.conservativeResize(n, m + a);
    Sm.conservativeResize(n, m + a);
    V.rightCols(a) = N;
    Sp.rightCols(a) = ApB;
    Sm.rightCols(a) = AmB;
    return a;
  };
  std::vector<int> order(n);
  for (int i = 0; i < n; i++)
    order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return P.diag(x) < P.diag(y); });
  // unit vectors on the lowest differences, several per root: a root whose symmetry no guess carries is never found
  const int nguess = std::min(n, std::max(nsolve, 4 * nroots));
  Mat G = Mat::Zero(n, nguess);
  for (int k = 0; k < nguess; k++)
    G(order[k], k) = 1.0;
  add(G);
  Vec w;
  Mat xp, xm, Pp, Pm;
  bool converged = false;
  for (info.iterations = 1; info.iterations <= max_iter; info.iterations++) {
    const Mat Ap = V.transpose() * Sp, Am = V.transpose() * Sm;
    if (tda) {
      Eigen::SelfAdjointEigenSolver<Mat> es(0.25 * (Ap + Am + Ap.transpose() + Am.transpose()));
      const int k = std::min<int>(nsolve, static_cast<int>(V.cols()));
      w = es.eigenvalues().head(k);
      xp = xm = es.eigenvectors().leftCols(k);
    }
    else {
      Eigen::SelfAdjointEigenSolver<Mat> amb(0.5 * (Am + Am.transpose()));
      if (amb.eigenvalues().minCoeff() <= 0.0)
        throw std::runtime_error("TDDFT: A - B is not positive definite, the reference is unstable");
      const Vec sq = amb.eigenvalues().cwiseSqrt();
      const Mat T = amb.eigenvectors() * sq.asDiagonal() * amb.eigenvectors().transpose();
      const Mat Ti = amb.eigenvectors() * sq.cwiseInverse().asDiagonal() * amb.eigenvectors().transpose();
      const Mat M = T * Ap * T;
      Eigen::SelfAdjointEigenSolver<Mat> es(0.5 * (M + M.transpose()));
      int skip = 0;
      while (skip < es.eigenvalues().size() && es.eigenvalues()(skip) <= 0.0)
        skip++;
      const int k = std::min<int>(nsolve, static_cast<int>(es.eigenvalues().size()) - skip);
      w = es.eigenvalues().segment(skip, k).cwiseSqrt();
      const Mat Z = es.eigenvectors().middleCols(skip, k);
      xp = T * Z * w.cwiseSqrt().cwiseInverse().asDiagonal();
      xm = Ti * Z * w.cwiseSqrt().asDiagonal();
    }
    // every root of the window converged, not only those asked for: a strongly coupled root whose first Ritz value lies
    // above the lowest ones (ethylene's pi-pi* in TDA) is refined only if its correction is added
    const int k = static_cast<int>(w.size()), kr = k;
    const Mat Vp = V * xp, Vm = V * xm;
    Mat R1 = Sp * xp - Vm * w.asDiagonal(), R2 = Sm * xm - Vp * w.asDiagonal();
    if (tda)
      R1 = 0.5 * (R1 + R2);
    Mat C(n, 0);
    double worst = 0.0;
    for (int r = 0; r < kr; r++) {
      const double rn = tda ? R1.col(r).norm() : std::sqrt(R1.col(r).squaredNorm() + R2.col(r).squaredNorm());
      worst = std::max(worst, rn);
      if (rn < tol)
        continue;
      // TDA: (diag - w) d = -r; RPA: the pair [diag, -w; -w, diag] (d+, d-) = -(R1, R2) solved per element
      Vec cp(n), cm(n);
      for (int i = 0; i < n; i++) {
        const double D = P.diag(i), wr = w(r);
        double den = tda ? wr - D : D * D - wr * wr;
        if (std::abs(den) < 1e-8)
          den = den < 0 ? -1e-8 : 1e-8;
        cp(i) = tda ? R1(i, r) / den : -(D * R1(i, r) + wr * R2(i, r)) / den;
        cm(i) = tda ? 0.0 : -(D * R2(i, r) + wr * R1(i, r)) / den;
      }
      C.conservativeResize(n, C.cols() + (tda ? 1 : 2));
      C.col(C.cols() - 1) = tda ? cp : cm;
      if (!tda)
        C.col(C.cols() - 2) = cp;
    }
    if (k >= nroots && C.cols() == 0) {
      converged = true;
      break;
    }
    if (V.cols() + C.cols() > maxsub) {
      // thick restart on the Ritz vectors (both X + Y and X - Y for RPA) and those of the iteration before, which keep
      // the direction a plain collapse loses; products recombined
      const int kp = static_cast<int>(Pp.cols());
      Mat Q = Mat::Zero(V.cols(), (tda ? k : 2 * k) + (tda ? kp : 2 * kp));
      Q.leftCols(k) = xp;
      if (!tda)
        Q.middleCols(k, k) = xm;
      if (kp > 0) {
        Q.block(0, tda ? k : 2 * k, Pp.rows(), kp) = Pp;
        if (!tda)
          Q.block(0, 2 * k + kp, Pm.rows(), kp) = Pm;
      }
      Eigen::HouseholderQR<Mat> qr(Q);
      const Mat Qo = qr.householderQ() * Mat::Identity(Q.rows(), Q.cols());
      V = (V * Qo).eval();
      Sp = (Sp * Qo).eval();
      Sm = (Sm * Qo).eval();
      Pp.resize(0, 0);
      Pm.resize(0, 0);
    }
    else {
      // the Ritz coefficients of this iteration; V only grows until the next restart, so they stay valid padded with 0
      Pp = xp;
      Pm = xm;
    }
    if (add(C) == 0 && C.cols() > 0) {
      occ::log::warn("TDDFT: Davidson subspace no longer grows (largest residual {:.2e})", worst);
      converged = worst < 100 * tol;
      break;
    }
  }
  if (!converged)
    throw std::runtime_error("TDDFT: Davidson did not converge in " + std::to_string(max_iter) + " iterations");
  omega = w.head(nroots);
  XpY = V * xp.leftCols(nroots);
  XmY = V * xm.leftCols(nroots);
  info.seconds_total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
}

TDProducts td_products(const Wavefunction &scf, const TDKernel &kernel, const bool triplet) {
  const int no = static_cast<int>(scf.mo.n_alpha), nmo = static_cast<int>(scf.mo.C.cols()), nv = nmo - no;
  const Mat Co = scf.mo.C.leftCols(no), Cv = scf.mo.C.rightCols(nv);
  TDProducts P;
  P.diag.resize(no * nv);
  for (int i = 0; i < no; i++)
    for (int a = 0; a < nv; a++)
      P.diag(i * nv + a) = scf.mo.energies(no + a) - scf.mo.energies(i);
  auto jkb = std::make_shared<ExchangeBuilder>(scf.basis, kernel);
  const Mat D0 = Co * Co.transpose();
  const bool hasK = jkb->exchange();
  auto fxc = kernel.fxc_ao;
  //(A + B) v = 4 J[T] - 2 K_sym[T] + 2 F (singlet; triplet without J), (A - B) v = -2 K_anti[T] (less the
  //differences), K the kernel's exchange, T = Co v Cv^T, projected as Co^T X Cv; F = (Fa +- Fb) / 2 at (Ts, +-Ts)
  P.apply = [=](const Mat &V, Mat &ApB, Mat &AmB) {
    const int m = static_cast<int>(V.cols());
    ApB.resize(no * nv, m);
    AmB.setZero(no * nv, m);
    std::vector<Mat> T(m), Ts(m);
    for (int k = 0; k < m; k++) {
      const Mat v = Eigen::Map<const Mat>(V.col(k).data(), nv, no).transpose();
      T[k] = Co * v * Cv.transpose();
      Ts[k] = 0.5 * (T[k] + T[k].transpose());
    }
    std::vector<Mat> J(m), Ks(m), Ka(m), Fa, Fb;
    if (hasK) {
      const std::vector<JKPair> jk = (*jkb)(T);
      for (int k = 0; k < m; k++) {
        J[k] = jk[k].J;
        Ks[k] = 0.5 * (jk[k].K + jk[k].K.transpose());
        Ka[k] = 0.5 * (jk[k].K - jk[k].K.transpose());
      }
    }
    else if (!triplet) {
      // not coulomb_list: it screens every density by the first one's shell-block norms
      const std::vector<JKPair> jk = (*jkb)(Ts, false);
      for (int k = 0; k < m; k++)
        J[k] = jk[k].J;
    }
    if (fxc) {
      std::vector<Mat> Tb = Ts;
      if (triplet)
        for (Mat &t : Tb)
          t = -t;
      fxc(D0, D0, Ts, Tb, Fa, Fb);
    }
    for (int k = 0; k < m; k++) {
      Mat X = Mat::Zero(Co.rows(), Co.rows());
      if (!triplet)
        X += 4.0 * J[k];
      if (hasK)
        X -= 2.0 * Ks[k];
      if (fxc)
        X += triplet ? Mat(Fa[k] - Fb[k]) : Mat(Fa[k] + Fb[k]);
      const Mat p = Co.transpose() * X * Cv;
      ApB.col(k) = Eigen::Map<const Vec>(Mat(p.transpose()).data(), no * nv);
      if (hasK) {
        const Mat q = -2.0 * (Co.transpose() * Ka[k] * Cv);
        AmB.col(k) = Eigen::Map<const Vec>(Mat(q.transpose()).data(), no * nv);
      }
    }
  };
  return P;
}

TDProducts td_products_unrestricted(const Wavefunction &scf, const TDKernel &kernel) {
  const int nbf = static_cast<int>(scf.mo.n_ao), nmo = static_cast<int>(scf.mo.C.cols());
  const int noa = static_cast<int>(scf.mo.n_alpha), nob = static_cast<int>(scf.mo.n_beta), nva = nmo - noa, nvb = nmo - nob;
  const int na = noa * nva, nb = nob * nvb;
  const Mat Ca = block::a(scf.mo.C), Cb = block::b(scf.mo.C);
  const Vec ea = block::a(scf.mo.energies), eb = block::b(scf.mo.energies);
  const Mat Coa = Ca.leftCols(noa), Cva = Ca.rightCols(nva), Cob = Cb.leftCols(nob), Cvb = Cb.rightCols(nvb);
  TDProducts P;
  P.diag.resize(na + nb);
  for (int i = 0; i < noa; i++)
    for (int a = 0; a < nva; a++)
      P.diag(i * nva + a) = ea(noa + a) - ea(i);
  for (int i = 0; i < nob; i++)
    for (int a = 0; a < nvb; a++)
      P.diag(na + i * nvb + a) = eb(nob + a) - eb(i);
  auto jkb = std::make_shared<ExchangeBuilder>(scf.basis, kernel);
  const Mat D0a = Coa * Coa.transpose(), D0b = Cob * Cob.transpose();
  const bool hasK = jkb->exchange();
  auto fxc = kernel.fxc_ao;
  P.apply = [=](const Mat &V, Mat &ApB, Mat &AmB) {
    const int m = static_cast<int>(V.cols());
    ApB.resize(na + nb, m);
    AmB.setZero(na + nb, m);
    std::vector<Mat> T(2 * m), Tsa(m), Tsb(m), Tt(m);
    for (int k = 0; k < m; k++) {
      const Mat va = Eigen::Map<const Mat>(V.col(k).data(), nva, noa).transpose();
      const Mat vb = Eigen::Map<const Mat>(V.col(k).data() + na, nvb, nob).transpose();
      T[k] = Coa * va * Cva.transpose();
      T[m + k] = Cob * vb * Cvb.transpose();
      Tsa[k] = 0.5 * (T[k] + T[k].transpose());
      Tsb[k] = 0.5 * (T[m + k] + T[m + k].transpose());
      Tt[k] = Tsa[k] + Tsb[k];
    }
    std::vector<JKPair> jk;
    std::vector<Mat> J(m), Fa, Fb;
    if (hasK) {
      jk = (*jkb)(T);
      for (int k = 0; k < m; k++)
        J[k] = jk[k].J + jk[m + k].J;
    }
    else {
      const std::vector<JKPair> j = (*jkb)(Tt, false);
      for (int k = 0; k < m; k++)
        J[k] = j[k].J;
    }
    if (fxc)
      fxc(D0a, D0b, Tsa, Tsb, Fa, Fb);
    for (int k = 0; k < m; k++)
      for (int s = 0; s < 2; s++) {
        const Mat &Co = s == 0 ? Coa : Cob, &Cv = s == 0 ? Cva : Cvb;
        const int no = static_cast<int>(Co.cols()), nv = static_cast<int>(Cv.cols()), off = s == 0 ? 0 : na;
        Mat X = 2.0 * J[k];
        if (fxc)
          X += 2.0 * (s == 0 ? Fa[k] : Fb[k]);
        if (hasK) {
          const Mat &K = jk[s * m + k].K;
          X -= K + K.transpose();
          const Mat q = -(Co.transpose() * (K - K.transpose()) * Cv);
          AmB.col(k).segment(off, no * nv) = Eigen::Map<const Vec>(Mat(q.transpose()).data(), no * nv);
        }
        const Mat p = Co.transpose() * X * Cv;
        ApB.col(k).segment(off, no * nv) = Eigen::Map<const Vec>(Mat(p.transpose()).data(), no * nv);
      }
  };
  return P;
}

TDUResult tddft_unrestricted(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts) {
  if (scf.mo.kind != SpinorbitalKind::Unrestricted)
    throw std::runtime_error("TDDFT: tddft_unrestricted needs a UHF/UKS reference");
  const int nmo = static_cast<int>(scf.mo.C.cols());
  TDUResult res;
  res.n_occ_a = static_cast<int>(scf.mo.n_alpha);
  res.n_occ_b = static_cast<int>(scf.mo.n_beta);
  res.n_vir_a = nmo - res.n_occ_a;
  res.n_vir_b = nmo - res.n_occ_b;
  res.tda = opts.tda;
  res.kernel = kernel.name;
  const int noa = res.n_occ_a, nva = res.n_vir_a, nob = res.n_occ_b, nvb = res.n_vir_b, na = noa * nva;
  const int want = std::min(std::max(1, opts.nroots), na + nob * nvb);
  Vec w;
  Mat XpY, XmY;
  td_davidson(td_products_unrestricted(scf, kernel), want, opts.tda, opts.tol, opts.max_iter, w, XpY, XmY, res.info);
  const Mat Ca = block::a(scf.mo.C), Cb = block::b(scf.mo.C);
  IntegralEngine engine(scf.basis);
  for (int k = 0; k < want; k++) {
    TDURoot r;
    r.omega = w(k);
    const Vec x = 0.5 * (XpY.col(k) + XmY.col(k)), y = 0.5 * (XpY.col(k) - XmY.col(k));
    r.Xa = Eigen::Map<const Mat>(x.data(), nva, noa).transpose();
    r.Ya = Eigen::Map<const Mat>(y.data(), nva, noa).transpose();
    r.Xb = Eigen::Map<const Mat>(x.data() + na, nvb, nob).transpose();
    r.Yb = Eigen::Map<const Mat>(y.data() + na, nvb, nob).transpose();
    // the spin-summed transition density through the restricted multipole, -2 tr(D r): D = T_sym
    const Mat T = Ca.leftCols(noa) * (r.Xa + r.Ya) * Ca.rightCols(nva).transpose() +
                  Cb.leftCols(nob) * (r.Xb + r.Yb) * Cb.rightCols(nvb).transpose();
    MolecularOrbitals m;
    m.kind = SpinorbitalKind::Restricted;
    m.D = 0.5 * (T + T.transpose());
    const Vec d = engine.multipole(1, m);
    for (int c = 0; c < 3; c++)
      r.mu(c) = -0.5 * d(c);
    r.f = 2.0 / 3.0 * r.omega * r.mu.squaredNorm();
    res.roots.push_back(r);
  }
  occ::log::info("{} unrestricted {}: {} roots, first {:.6f} Eh", kernel.name, opts.tda ? "TDA" : "RPA", want, w(0));
  return res;
}

Mat td_relaxed_difference_density(const Wavefunction &scf, const TDKernel &kernel, const TDRoot &root,
                                  const double tol, int *iterations) {
  if (scf.mo.kind != SpinorbitalKind::Restricted)
    throw std::runtime_error("TDDFT: the relaxed density needs a restricted reference");
  const int no = static_cast<int>(scf.mo.n_alpha), nmo = static_cast<int>(scf.mo.C.cols()), nv = nmo - no;
  const Mat &C = scf.mo.C, Co = C.leftCols(no), Cv = C.rightCols(nv);
  // spin-orbital amplitudes of either spin, (X + Y) / sqrt 2 and (X - Y) / sqrt 2, and the unrelaxed part T per spin
  const Mat P = (root.X + root.Y) / std::sqrt(2.0), M = (root.X - root.Y) / std::sqrt(2.0);
  Mat T = Mat::Zero(nmo, nmo);
  T.topLeftCorner(no, no) = -0.5 * (P * P.transpose() + M * M.transpose());
  T.bottomRightCorner(nv, nv) = 0.5 * (P.transpose() * P + M.transpose() * M);
  const Mat Vp = Co * P * Cv.transpose(), Vm = Co * M * Cv.transpose(), Tao = C * T * C.transpose();
  const Mat Vps = 0.5 * (Vp + Vp.transpose());
  const ExchangeBuilder jkb(scf.basis, kernel, false);
  const std::vector<JKPair> jk = jkb({Vp, Vm, Tao});
  // H+[V] = 4 J[V] - (K[V] + K[V]^T) + 2 F[V], H-[V] = K[V]^T - K[V], K the kernel's exchange, F either spin's kernel
  Mat Hp = 4.0 * jk[0].J, Hm = Mat::Zero(C.rows(), C.rows()), HT = 4.0 * jk[2].J, W = Mat::Zero(C.rows(), C.rows());
  if (jkb.exchange()) {
    Hp -= jk[0].K + jk[0].K.transpose();
    Hm = jk[1].K.transpose() - jk[1].K;
    HT -= jk[2].K + jk[2].K.transpose();
  }
  const Mat D0 = Co * Co.transpose();
  if (kernel.fxc_ao) {
    std::vector<Mat> Fa, Fb, Ga, Gb;
    kernel.fxc_ao(D0, D0, {Vps, Tao}, {Vps, Tao}, Fa, Fb);
    Hp += 2.0 * Fa[0];
    HT += 2.0 * Fa[1];
    // the third derivative contracted twice with (X + Y): d/de of the kernel product at the ground density D0 + e Vps
    const double e = 1e-4;
    kernel.fxc_ao(D0 + e * Vps, D0 + e * Vps, {Vps}, {Vps}, Fa, Fb);
    kernel.fxc_ao(D0 - e * Vps, D0 - e * Vps, {Vps}, {Vps}, Ga, Gb);
    W = (Fa[0] - Ga[0]) / (2.0 * e);
  }
  const Mat Hpvv = Cv.transpose() * Hp * Cv, Hmvv = Cv.transpose() * Hm * Cv, Hpoo = Co.transpose() * Hp * Co,
            Hmoo = Co.transpose() * Hm * Co;
  const Mat R = P * Hpvv.transpose() + M * Hmvv.transpose() - Hpoo.transpose() * P - Hmoo.transpose() * M +
                Co.transpose() * HT * Cv + 2.0 * (Co.transpose() * W * Cv);
  // (A + B) Z = -R by conjugate gradients preconditioned with the orbital-energy differences
  const TDProducts prod = td_products(scf, kernel, false);
  const int n = no * nv;
  auto apply = [&](const Vec &v) {
    Mat ApB, AmB;
    prod.apply(Eigen::Map<const Mat>(v.data(), n, 1), ApB, AmB);
    return Vec(ApB.col(0) + prod.diag.cwiseProduct(v));
  };
  const Vec b = -Eigen::Map<const Vec>(Mat(R.transpose()).data(), n);
  Vec x = b.cwiseQuotient(prod.diag), r = b - apply(x), zr = r.cwiseQuotient(prod.diag), p = zr;
  double rz = r.dot(zr);
  int it = 0;
  for (; it < 200 && r.norm() > tol; it++) {
    const Vec Ap = apply(p);
    const double al = rz / p.dot(Ap);
    x += al * p;
    r -= al * Ap;
    zr = r.cwiseQuotient(prod.diag);
    const double rzn = r.dot(zr);
    p = zr + rzn / rz * p;
    rz = rzn;
  }
  if (r.norm() > tol)
    throw std::runtime_error("TDDFT: the Z-vector equations did not converge");
  if (iterations)
    *iterations = it;
  const Mat Z = Eigen::Map<const Mat>(x.data(), nv, no).transpose();
  const Mat dz = Co * Z * Cv.transpose();
  return 2.0 * (Tao + 0.5 * (dz + dz.transpose()));
}

TDResult tddft(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts) {
  if (scf.mo.kind != SpinorbitalKind::Restricted)
    throw std::runtime_error("TDDFT: the reference must be restricted (RHF/RKS)");
  const int no = static_cast<int>(scf.mo.n_alpha), nmo = static_cast<int>(scf.mo.C.cols()), nv = nmo - no;
  const int n = no * nv;
  const int want = std::min(std::max(1, opts.nroots), n);
  const Mat Co = scf.mo.C.leftCols(no), Cv = scf.mo.C.rightCols(nv);
  IntegralEngine engine(scf.basis);
  TDResult res;
  res.n_occ = no;
  res.n_vir = nv;
  res.tda = opts.tda;
  res.triplet = opts.triplet;
  res.kernel = kernel.name;
  res.solver = opts.solver == "dense" || (opts.solver != "davidson" && n <= 2000) ? "dense" : "davidson";
  // a kernel with products only (meta-GGA) has no dense matrix
  if (kernel.fxc_ao && !kernel.fxc) {
    if (opts.solver == "dense")
      throw std::runtime_error("TDDFT: " + kernel.name + " has no dense kernel; use the Davidson");
    res.solver = "davidson";
  }
  Vec w;
  Mat XpY, XmY;
  if (res.solver == "davidson")
    td_davidson(td_products(scf, kernel, opts.triplet), want, opts.tda, opts.tol, opts.max_iter, w, XpY, XmY, res.info);
  else {
    const T4 ovov = mo_eri_general(engine, Co, Cv, Co, Cv);
    const double cx = kernel.exchange_factor, clr = kernel.lr_factor, kj = opts.triplet ? 0.0 : 2.0;
    Mat A(n, n), B(n, n);
    T4 oovv, oovv_lr, ovov_lr;
    if (cx != 0.0)
      oovv = mo_eri_general(engine, Co, Co, Cv, Cv);
    if (clr != 0.0) {
      IntegralEngine lr(scf.basis);
      lr.set_range_separated_omega(kernel.lr_omega);
      oovv_lr = mo_eri_general(lr, Co, Co, Cv, Cv);
      ovov_lr = mo_eri_general(lr, Co, Cv, Co, Cv);
    }
    for (int i = 0; i < no; i++)
      for (int a = 0; a < nv; a++)
        for (int j = 0; j < no; j++)
          for (int b = 0; b < nv; b++) {
            const double J = kj * ovov(i, a, j, b);
            A(i * nv + a, j * nv + b) = cx != 0.0 ? J - cx * oovv(i, j, a, b) : J;
            B(i * nv + a, j * nv + b) = cx != 0.0 ? J - cx * ovov(i, b, j, a) : J;
            if (clr != 0.0) {
              A(i * nv + a, j * nv + b) -= clr * oovv_lr(i, j, a, b);
              B(i * nv + a, j * nv + b) -= clr * ovov_lr(i, b, j, a);
            }
          }
    if (kernel.fxc) {
      const Mat K = kernel.fxc(Co, Cv, opts.triplet);
      A += K;
      B += K;
    }
    const Vec &e = scf.mo.energies;
    for (int i = 0; i < no; i++)
      for (int a = 0; a < nv; a++)
        A(i * nv + a, i * nv + a) += e(no + a) - e(i);
    if (opts.tda) {
      Eigen::SelfAdjointEigenSolver<Mat> es(0.5 * (A + A.transpose()));
      w = es.eigenvalues().head(want);
      XpY = XmY = es.eigenvectors().leftCols(want);
    }
    else {
      Eigen::SelfAdjointEigenSolver<Mat> amb(0.5 * ((A - B) + (A - B).transpose()));
      if (amb.eigenvalues().minCoeff() <= 0.0)
        throw std::runtime_error("TDDFT: A - B is not positive definite, the reference is unstable");
      const Vec s = amb.eigenvalues().cwiseSqrt();
      const Mat T = amb.eigenvectors() * s.asDiagonal() * amb.eigenvectors().transpose();
      const Mat Ti = amb.eigenvectors() * s.cwiseInverse().asDiagonal() * amb.eigenvectors().transpose();
      const Mat M = T * (A + B) * T;
      Eigen::SelfAdjointEigenSolver<Mat> es(0.5 * (M + M.transpose()));
      // w^2 < 0 is an instability of the reference (HF ethylene's triplet); those roots are left out, as PySCF does
      int skip = 0;
      while (skip < n && es.eigenvalues()(skip) <= 0.0)
        skip++;
      if (skip > 0)
        occ::log::warn("TDDFT: {} imaginary excitation(s) left out, the reference is unstable in this channel", skip);
      if (skip + want > n)
        throw std::runtime_error("TDDFT: fewer real excitations than roots asked for");
      w = es.eigenvalues().segment(skip, want).cwiseSqrt();
      const Mat Z = es.eigenvectors().middleCols(skip, want);
      XpY = T * Z * w.cwiseSqrt().cwiseInverse().asDiagonal();
      XmY = Ti * Z * w.cwiseSqrt().asDiagonal();
    }
  }
  for (int k = 0; k < want; k++) {
    TDRoot r;
    r.omega = w(k);
    r.X = Mat(no, nv);
    r.Y = Mat(no, nv);
    for (int i = 0; i < no; i++)
      for (int a = 0; a < nv; a++) {
        r.X(i, a) = 0.5 * (XpY(i * nv + a, k) + XmY(i * nv + a, k));
        r.Y(i, a) = 0.5 * (XpY(i * nv + a, k) - XmY(i * nv + a, k));
      }
    // IntegralEngine::multipole gives -2 tr(D r) of a restricted D: D the symmetrised transition density over two
    if (!opts.triplet) {
      MolecularOrbitals m = scf.mo;
      const Mat T = td_transition_density(r, Co, Cv);
      m.D = 0.5 * (T + T.transpose());
      const Vec d = engine.multipole(1, m);
      for (int c = 0; c < 3; c++)
        r.mu(c) = -0.5 * d(c);
      r.f = 2.0 / 3.0 * r.omega * r.mu.squaredNorm();
    }
    res.roots.push_back(r);
  }
  res.root = std::clamp(opts.root, 0, want - 1);
  Mat D = Mat::Zero(nmo, nmo);
  D.diagonal().head(no).setConstant(2.0);
  D += td_difference_density(res.roots[res.root], no, nmo);
  Eigen::SelfAdjointEigenSolver<Mat> nat(D);
  res.occupations = nat.eigenvalues().reverse();
  const Mat U = nat.eigenvectors().rowwise().reverse();
  Wavefunction &w0 = res.natural;
  w0 = scf;
  w0.mo.C = scf.mo.C * U;
  w0.mo.occupation = 0.5 * res.occupations;
  w0.mo.energies = Vec::Zero(nmo);
  w0.mo.D = 0.5 * w0.mo.C * res.occupations.asDiagonal() * w0.mo.C.transpose();
  w0.method = opts.tda ? "TDA" : "TDDFT";
  w0.energy.total = scf.energy.total + res.roots[res.root].omega;
  occ::log::info("{} {} {}: {} roots, first {:.6f} Eh", kernel.name, opts.tda ? "TDA" : "RPA",
                 opts.triplet ? "triplet" : "singlet", want, w(0));
  return res;
}

} // namespace occ::qm::cc
