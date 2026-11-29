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
// The basis is evaluated on the grid once, in batches of 128 points with the functions below the screen dropped.
struct FxcProducts {
  DFTMethod method;
  gto::AOBasis basis;
  std::shared_ptr<occ::numint::MolecularGrid> grid;
  std::shared_ptr<TDKernelGrid> settings;
  bool gga{false};
  struct Batch {
    size_t first{0};
    int np{0};
    std::vector<int> idx;
    Mat phi, dphi[3];
    Vec w, r2[3], rs[6], s2[6], vs[3], ga[3], gb[3];
  };
  std::vector<Batch> batches;
  Mat D0a, D0b;
  bool cached{false};

  void evaluate(Batch &b) const {
    const auto &mg = grid->get_molecular_grid_points();
    const auto g = occ::gto::evaluate_basis(basis, mg.points().middleCols(b.first, b.np), gga ? 1 : 0);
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
  // ground-state densities, gradients and libxc's derivatives per batch
  void setup(const Mat &Da, const Mat &Db) {
    D0a = Da;
    D0b = Db;
    const auto &mg = grid->get_molecular_grid_points();
    const size_t npt = mg.weights().size(), block = 128;
    if (batches.empty()) {
      for (size_t l = 0; l < npt; l += block) {
        Batch b;
        b.first = l;
        b.np = static_cast<int>(std::min(block, npt - l));
        batches.push_back(b);
      }
    }
    size_t kept = 0;
    for (Batch &b : batches) {
      evaluate(b);
      kept += b.idx.size() * static_cast<size_t>(b.np);
    }
    settings->points = npt;
    settings->function_points = kept;
    cached = settings->cache &&
             kept * (gga ? 4 : 1) * sizeof(double) <= settings->cache_mb * size_t(1024) * 1024;
#pragma omp parallel for schedule(dynamic)
    for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
      Batch &b = batches[bi];
      if (!cached)
        evaluate(b);
      const int np = b.np;
      b.w = mg.weights().segment(b.first, np);
      const Mat Pa = b.phi * sub(Da, b.idx), Pb = b.phi * sub(Db, b.idx);
      const Vec ra = Pa.cwiseProduct(b.phi).rowwise().sum(), rb = Pb.cwiseProduct(b.phi).rowwise().sum();
      for (int c = 0; c < 3; c++) {
        b.ga[c] = gga ? Vec(2.0 * Pa.cwiseProduct(b.dphi[c]).rowwise().sum()) : Vec::Zero(np);
        b.gb[c] = gga ? Vec(2.0 * Pb.cwiseProduct(b.dphi[c]).rowwise().sum()) : Vec::Zero(np);
      }
      std::vector<double> rh(2 * np), sg(3 * np), vr(2 * np), vs(3 * np), r2(3 * np), rs(6 * np), s2(6 * np);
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
        b.rs[c] = b.s2[c] = Vec::Zero(np);
      for (const auto &f : method.functionals_polarized) {
        xc_func_type func;
        if (xc_func_init(&func, static_cast<int>(f.id()), XC_POLARIZED) != 0)
          throw std::runtime_error("TDDFT kernel: libxc cannot initialise " + f.name());
        const bool isg = func.info->family != XC_FAMILY_LDA;
        if (isg) {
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
        }
      }
      if (!cached) {
        b.phi.resize(0, 0);
        for (int c = 0; c < 3; c++)
          b.dphi[c].resize(0, 0);
      }
    }
  }
  // F_a, F_b for every trial pair (Ta[k], Tb[k]), symmetric AO matrices
  void apply(const std::vector<Mat> &Ta, const std::vector<Mat> &Tb, std::vector<Mat> &Fa, std::vector<Mat> &Fb) {
    const int nbf = static_cast<int>(D0a.rows()), nk = static_cast<int>(Ta.size());
    Fa.assign(nk, Mat::Zero(nbf, nbf));
    Fb.assign(nk, Mat::Zero(nbf, nbf));
    // closed shell (D0a = D0b) with t_b = +-t_a: F_b = +-F_a, only F_a is integrated
    std::vector<int> sym(nk, 0);
    const bool closed = D0a == D0b;
    for (int k = 0; k < nk && closed; k++)
      sym[k] = Tb[k] == Ta[k] ? 1 : (Tb[k] == -Ta[k] ? -1 : 0);
#pragma omp parallel
    {
      std::vector<Mat> fa(nk, Mat::Zero(nbf, nbf)), fb(nk, Mat::Zero(nbf, nbf));
      Batch tmp;
#pragma omp for schedule(dynamic)
      for (int bi = 0; bi < static_cast<int>(batches.size()); bi++) {
        const Batch &b0 = batches[bi];
        const Batch *bp = &b0;
        if (!cached) {
          tmp.first = b0.first;
          tmp.np = b0.np;
          tmp.idx = b0.idx;
          evaluate(tmp);
          bp = &tmp;
        }
        const Batch &b = *bp;
        const int np = b.np, nb = static_cast<int>(b0.idx.size());
        if (nb == 0)
          continue;
        for (int k = 0; k < nk; k++) {
          const int s = sym[k];
          const Mat Xa = b.phi * sub(Ta[k], b0.idx), Xb = s != 0 ? Mat(s * Xa) : Mat(b.phi * sub(Tb[k], b0.idx));
          const Vec ta = Xa.cwiseProduct(b.phi).rowwise().sum(), tb = Xb.cwiseProduct(b.phi).rowwise().sum();
          Vec pa = b0.r2[0].cwiseProduct(ta) + b0.r2[1].cwiseProduct(tb);
          Vec pb = b0.r2[1].cwiseProduct(ta) + b0.r2[2].cwiseProduct(tb);
          Mat Ma = 0.5 * pa.asDiagonal() * b.phi, Mb;
          if (gga) {
            Vec gta[3], gtb[3];
            Vec Daa = Vec::Zero(np), Dab = Vec::Zero(np), Dbb = Vec::Zero(np);
            for (int c = 0; c < 3; c++) {
              gta[c] = 2.0 * Xa.cwiseProduct(b.dphi[c]).rowwise().sum();
              gtb[c] = 2.0 * Xb.cwiseProduct(b.dphi[c]).rowwise().sum();
              Daa += 2.0 * b0.ga[c].cwiseProduct(gta[c]);
              Dab += b0.ga[c].cwiseProduct(gtb[c]) + b0.gb[c].cwiseProduct(gta[c]);
              Dbb += 2.0 * b0.gb[c].cwiseProduct(gtb[c]);
            }
            const Vec *R = b0.rs, *S = b0.s2;
            pa += R[0].cwiseProduct(Daa) + R[1].cwiseProduct(Dab) + R[2].cwiseProduct(Dbb);
            pb += R[3].cwiseProduct(Daa) + R[4].cwiseProduct(Dab) + R[5].cwiseProduct(Dbb);
            const Vec Qaa = R[0].cwiseProduct(ta) + R[3].cwiseProduct(tb) + S[0].cwiseProduct(Daa) + S[1].cwiseProduct(Dab) + S[2].cwiseProduct(Dbb);
            const Vec Qab = R[1].cwiseProduct(ta) + R[4].cwiseProduct(tb) + S[1].cwiseProduct(Daa) + S[3].cwiseProduct(Dab) + S[4].cwiseProduct(Dbb);
            const Vec Qbb = R[2].cwiseProduct(ta) + R[5].cwiseProduct(tb) + S[2].cwiseProduct(Daa) + S[4].cwiseProduct(Dab) + S[5].cwiseProduct(Dbb);
            Ma = 0.5 * pa.asDiagonal() * b.phi;
            if (s == 0)
              Mb = 0.5 * pb.asDiagonal() * b.phi;
            for (int c = 0; c < 3; c++) {
              const Vec Va = 2.0 * Qaa.cwiseProduct(b0.ga[c]) + Qab.cwiseProduct(b0.gb[c]) + 2.0 * b0.vs[0].cwiseProduct(gta[c]) + b0.vs[1].cwiseProduct(gtb[c]);
              Ma.noalias() += Va.asDiagonal() * b.dphi[c];
              if (s != 0)
                continue;
              const Vec Vb = 2.0 * Qbb.cwiseProduct(b0.gb[c]) + Qab.cwiseProduct(b0.ga[c]) + 2.0 * b0.vs[2].cwiseProduct(gtb[c]) + b0.vs[1].cwiseProduct(gta[c]);
              Mb.noalias() += Vb.asDiagonal() * b.dphi[c];
            }
          }
          else if (s == 0)
            Mb = 0.5 * pb.asDiagonal() * b.phi;
          const Mat Ga = b.phi.transpose() * (b0.w.asDiagonal() * Ma);
          for (int j = 0; j < nb; j++)
            for (int i = 0; i < nb; i++)
              fa[k](b0.idx[i], b0.idx[j]) += Ga(i, j) + Ga(j, i);
          if (s != 0)
            continue;
          const Mat Gb = b.phi.transpose() * (b0.w.asDiagonal() * Mb);
          for (int j = 0; j < nb; j++)
            for (int i = 0; i < nb; i++)
              fb[k](b0.idx[i], b0.idx[j]) += Gb(i, j) + Gb(j, i);
        }
      }
#pragma omp critical
      for (int k = 0; k < nk; k++) {
        Fa[k] += fa[k];
        Fb[k] += fb[k];
      }
    }
    for (int k = 0; k < nk; k++)
      if (sym[k] != 0)
        Fb[k] = sym[k] * Fa[k];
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
  k.fxc_ao = [prod](const Mat &D0a, const Mat &D0b, const std::vector<Mat> &Ta, const std::vector<Mat> &Tb,
                    std::vector<Mat> &Fa, std::vector<Mat> &Fb) {
    const auto t0 = std::chrono::steady_clock::now();
    if (prod->D0a.size() != D0a.size() || prod->D0a != D0a || prod->D0b != D0b)
      prod->setup(D0a, D0b);
    prod->apply(Ta, Tb, Fa, Fb);
    prod->settings->seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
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
