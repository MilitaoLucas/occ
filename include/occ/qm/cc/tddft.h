#pragma once
#include <functional>
#include <memory>
#include <occ/qm/wavefunction.h>
#include <string>
#include <vector>

namespace occ::qm::cc {

/// How the kernel products use the grid: points in batches of batch along a
/// Morton curve of cell (bohr) cells, those where the ground-state density is
/// below rho_cut left out; the basis evaluated once and kept when it fits in
/// cache_mb (else per product), functions whose value and gradient stay
/// below screen on a batch dropped there; what it did: seconds spent, grid
/// points kept and kept (function, point) pairs.
struct TDKernelGrid {
  bool cache{true};
  double screen{1e-10};
  size_t cache_mb{4096};
  int batch{128};
  double cell{1.0}, rho_cut{1e-10};
  double seconds{0.0};
  size_t points{0}, function_points{0};
};

/// The response kernel of the ground state: the fraction of exact exchange
/// (with the long-range part of range-separated hybrids)
/// and, for a functional, its xc kernel f_ia,jb over the occupied x virtual
/// pairs (index i * n_vir + a) of the orbitals given, singlet or triplet. HF
/// and CIS: exchange_factor 1 and no fxc. occ::dft::td_kernel builds it.
struct TDKernel {
  double exchange_factor{1.0};
  /// range-separated hybrids: the exact exchange is exchange_factor K[1/r] + lr_factor K[erf(lr_omega r) / r]
  double lr_factor{0.0}, lr_omega{0.0};
  std::function<Mat(const Mat &Cocc, const Mat &Cvir, bool triplet)> fxc;
  /// The kernel as products: for spin densities D0a, D0b of the ground state
  /// and symmetric AO trial densities (Ta[k], Tb[k]), AO matrices with
  /// K[d, t_k] = sum_s <d_s|Fs[k]>, K the second variation of E_xc.
  std::function<void(const Mat &D0a, const Mat &D0b, const std::vector<Mat> &Ta, const std::vector<Mat> &Tb,
                     std::vector<Mat> &Fa, std::vector<Mat> &Fb)>
      fxc_ao;
  std::shared_ptr<TDKernelGrid> grid;
  /// auxiliary basis for the response's Coulomb products (RI-J, e.g.
  /// def2-universal-jfit); empty: exact four-centre J
  std::string jfit;
  /// memory for the four-centre integrals kept between the products of one
  /// solve (0: evaluated anew for every product)
  size_t eri_store_mb{4096};
  /// integral screening of the response's J/K builds (Schwarz bound times the
  /// shell-block norm of a normalised trial density)
  double eri_precision{1e-10};
  std::string name{"hf"};
};

/// What the iterative solver needs from the engine: the orbital-energy
/// differences of the pairs and the products of trial vectors (columns of V,
/// over the pairs) with A + B and A - B less those differences. An engine
/// provides apply as two Fock-like builds of non-symmetric densities.
struct TDProducts {
  Vec diag;
  std::function<void(const Mat &V, Mat &ApB, Mat &AmB)> apply;
};

struct TDSolverInfo {
  int iterations{0}, products{0};
  double seconds_products{0.0}, seconds_total{0.0};
};

/// Davidson on A (TDA, symmetric) or on the pair (A + B, A - B) in the
/// Stratmann-Scuseria-Frisch form (RPA): subspace matrices of both, the
/// symmetric reduced problem (A - B)^1/2 (A + B) (A - B)^1/2, residuals
/// preconditioned by the orbital-energy differences (RPA: both equations as a
/// 2 x 2 pair per element), thick restarts on the Ritz vectors. Converged
/// when every root's residual norm is below tol. Roots with omega^2 <= 0
/// (instabilities) are left out, as in the dense path. Returns omega and
/// X + Y, X - Y (columns), normalised (X+Y).(X-Y) = 1.
void td_davidson(const TDProducts &P, int nroots, bool tda, double tol, int max_iter, Vec &omega, Mat &XpY,
                 Mat &XmY, TDSolverInfo &info);

struct TDOptions {
  int nroots{5};
  bool tda{false};     ///< Tamm-Dancoff (CIS for HF), else full RPA / TDHF
  bool triplet{false}; ///< singlet or triplet spin adaptation
  int root{0};         ///< the root whose unrelaxed density becomes natural
  std::string solver{"auto"}; ///< "dense", "davidson", or "auto": dense up to 2000 pairs
  double tol{1e-7};    ///< Davidson: residual norm of every root
  int max_iter{200};
};

/// One excitation. X and Y are n_occ x n_vir, spin-adapted and normalised to
/// sum X^2 - Y^2 = 1, so the transition dipole is sqrt(2) sum (X + Y)_ia <i|r|a>.
struct TDRoot {
  double omega{0.0}; ///< excitation energy (Eh)
  double f{0.0};     ///< oscillator strength 2/3 omega |mu|^2, 0 for triplets
  Vec3 mu{0, 0, 0};  ///< transition dipole (au)
  Mat X, Y;
};

/// Linear response on a closed-shell reference. The unrelaxed density of the
/// selected root, D = D0 + dD with dD_ab = sum_i (X_ia X_ib + Y_ia Y_ib) and
/// dD_ij = -sum_a (X_ia X_ja + Y_ia Y_ja) for both spins together, is returned
/// as natural orbitals and occupations as CorrelatedDensity does.
struct TDResult {
  std::vector<TDRoot> roots;
  Wavefunction natural;
  Vec occupations; ///< over all MOs of natural, descending
  int n_occ{0}, n_vir{0}, root{0};
  bool tda{false}, triplet{false};
  std::string kernel, solver;
  TDSolverInfo info;
};

/// solver "dense": A and B are built from the MO integrals (ia|jb), (ij|ab) and
/// the kernel and diagonalised densely, o^2 v^2 memory, for molecules up to a
/// few thousand occupied-virtual pairs; "davidson": td_davidson on
/// td_products. Throws on an unrestricted reference and when A - B or the RPA
/// matrix is not positive definite (an instability of the reference).
TDResult tddft(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts = {});

/// The closed-shell products of the engine (J and K of the AO transition
/// densities, occ's direct four-centre builds) and the kernel's fxc_ao.
TDProducts td_products(const Wavefunction &scf, const TDKernel &kernel, bool triplet);

/// One excitation of an unrestricted reference: X, Y per spin (n_occ_s x
/// n_vir_s), sum over both spins of X^2 - Y^2 = 1, no spin adaptation (the
/// roots of every spin state reachable from the reference, as PySCF's TDU);
/// mu = sum_s (X + Y)_s <i|r|a>_s and f = 2/3 omega |mu|^2.
struct TDURoot {
  double omega{0.0}, f{0.0};
  Vec3 mu{0, 0, 0};
  Mat Xa, Xb, Ya, Yb;
};

struct TDUResult {
  std::vector<TDURoot> roots;
  int n_occ_a{0}, n_vir_a{0}, n_occ_b{0}, n_vir_b{0};
  bool tda{false};
  std::string kernel;
  TDSolverInfo info;
};

/// The products of an unrestricted reference, alpha pairs (i * n_vir_a + a)
/// then beta pairs: (A + B) v_s = 2 J[T_a + T_b] - 2 c_x K_sym[T_s] + 2 F_s,
/// (A - B) v_s = -2 c_x K_anti[T_s], T_s = C_occ,s v_s C_vir,s^T.
TDProducts td_products_unrestricted(const Wavefunction &scf, const TDKernel &kernel);

/// TDA / RPA on a UHF / UKS reference by the Davidson of td_davidson.
TDUResult tddft_unrestricted(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts = {});

/// The relaxed (Z-vector) difference density of a singlet root of a closed-
/// shell reference, after Furche and Ahlrichs (JCP 117, 7433 (2002)): T + Z
/// with T the unrelaxed part and (A + B) Z = -R solved by preconditioned
/// conjugate gradients on td_products; the third derivative of E_xc in R is
/// the central difference of the kernel products in the ground density.
/// Spin-summed, AO basis, symmetric; iterations of the solve returned.
Mat td_relaxed_difference_density(const Wavefunction &scf, const TDKernel &kernel, const TDRoot &root,
                                  double tol = 1e-9, int *iterations = nullptr);

/// Spin-summed unrelaxed difference density of a root in the MO basis of the
/// reference (n_mo x n_mo); its trace is 0.
Mat td_difference_density(const TDRoot &r, int n_occ, int n_mo);

/// AO transition density of a singlet root, sqrt(2) Co (X + Y) Cv^T, so that
/// rho_0n(r) = sum T_mn chi_m chi_n and the transition dipole is tr(T r).
Mat td_transition_density(const TDRoot &r, const Mat &Co, const Mat &Cv);

} // namespace occ::qm::cc
