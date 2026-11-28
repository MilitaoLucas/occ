#include <algorithm>
#include <memory>
#include <occ/dft/dft_method.h>
#include <occ/dft/fxc.h>
#include <occ/gto/gto.h>
#include <occ/numint/molecular_grid.h>
#include <stdexcept>
#include <vector>
#include <xc.h>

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

} // namespace

occ::qm::cc::TDKernel td_kernel(const std::string &method, const gto::AOBasis &basis,
                                const occ::numint::GridSettings &grid) {
  occ::qm::cc::TDKernel k;
  k.name = method;
  if (method.empty() || method == "hf" || method == "rhf")
    return k;
  DFTMethod m = get_dft_method(method);
  if (m.range_separated_parameters().omega != 0.0)
    throw std::runtime_error("TDDFT kernel: " + method + " is range-separated; its kernel is not implemented");
  k.exchange_factor = m.exchange_factor();
  bool gga = false;
  for (const auto &f : m.functionals_polarized) {
    const auto fam = f.family();
    if (fam == DensityFunctional::MGGA || fam == DensityFunctional::HMGGA)
      throw std::runtime_error("TDDFT kernel: " + method + " is a meta-GGA; its kernel is not implemented");
    gga = gga || fam == DensityFunctional::GGA || fam == DensityFunctional::HGGA;
  }
  auto g = std::make_shared<occ::numint::MolecularGrid>(basis, grid);
  g->populate_molecular_grid_points();
  // the kernel of the last orbitals per spin case, so TDA and RPA on the same reference share one grid pass
  struct Memo {
    Mat Co, Cv, K[2];
  };
  auto memo = std::make_shared<Memo>();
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
