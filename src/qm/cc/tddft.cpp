#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <occ/core/log.h>
#include <occ/qm/cc/tddft.h>
#include <occ/qm/cc/thc.h>
#include <occ/qm/integral_engine.h>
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

TDResult tddft(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts) {
  if (scf.mo.kind != SpinorbitalKind::Restricted)
    throw std::runtime_error("TDDFT: the reference must be restricted (RHF/RKS)");
  const int no = static_cast<int>(scf.mo.n_alpha), nmo = static_cast<int>(scf.mo.C.cols()), nv = nmo - no;
  const int n = no * nv;
  const int want = std::min(std::max(1, opts.nroots), n);
  const Mat Co = scf.mo.C.leftCols(no), Cv = scf.mo.C.rightCols(nv);
  IntegralEngine engine(scf.basis);
  const T4 ovov = mo_eri_general(engine, Co, Cv, Co, Cv);
  const double cx = kernel.exchange_factor, kj = opts.triplet ? 0.0 : 2.0;
  Mat A(n, n), B(n, n);
  T4 oovv;
  if (cx != 0.0)
    oovv = mo_eri_general(engine, Co, Co, Cv, Cv);
  for (int i = 0; i < no; i++)
    for (int a = 0; a < nv; a++)
      for (int j = 0; j < no; j++)
        for (int b = 0; b < nv; b++) {
          const double J = kj * ovov(i, a, j, b);
          A(i * nv + a, j * nv + b) = cx != 0.0 ? J - cx * oovv(i, j, a, b) : J;
          B(i * nv + a, j * nv + b) = cx != 0.0 ? J - cx * ovov(i, b, j, a) : J;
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
  TDResult res;
  res.n_occ = no;
  res.n_vir = nv;
  res.tda = opts.tda;
  res.triplet = opts.triplet;
  res.kernel = kernel.name;
  Vec w;
  Mat XpY, XmY;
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
  // <i|r|a> through IntegralEngine::multipole, which returns the electronic expectation -2 tr(D r) of a restricted
  // density: D the symmetrised E_ia over two, then -1/2 of the result
  Mat dip[3];
  for (int c = 0; c < 3; c++)
    dip[c] = Mat::Zero(no, nv);
  if (!opts.triplet) {
    MolecularOrbitals m = scf.mo;
    for (int i = 0; i < no; i++)
      for (int a = 0; a < nv; a++) {
        m.D = 0.5 * (Co.col(i) * Cv.col(a).transpose() + Cv.col(a) * Co.col(i).transpose());
        const Vec d = engine.multipole(1, m);
        for (int c = 0; c < 3; c++)
          dip[c](i, a) = -0.5 * d(c);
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
    if (!opts.triplet) {
      const Mat P = r.X + r.Y;
      for (int c = 0; c < 3; c++)
        r.mu(c) = std::sqrt(2.0) * (P.array() * dip[c].array()).sum();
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
