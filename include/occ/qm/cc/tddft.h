#pragma once
#include <functional>
#include <occ/qm/wavefunction.h>
#include <string>
#include <vector>

namespace occ::qm::cc {

/// The response kernel of the ground state: the fraction of exact exchange
/// and, for a functional, its xc kernel f_ia,jb over the occupied x virtual
/// pairs (index i * n_vir + a) of the orbitals given, singlet or triplet. HF
/// and CIS: exchange_factor 1 and no fxc. occ::dft::td_kernel builds it for
/// LDA, GGA and global hybrids.
struct TDKernel {
  double exchange_factor{1.0};
  std::function<Mat(const Mat &Cocc, const Mat &Cvir, bool triplet)> fxc;
  std::string name{"hf"};
};

struct TDOptions {
  int nroots{5};
  bool tda{false};     ///< Tamm-Dancoff (CIS for HF), else full RPA / TDHF
  bool triplet{false}; ///< singlet or triplet spin adaptation
  int root{0};         ///< the root whose unrelaxed density becomes natural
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
  std::string kernel;
};

/// A and B are built from the MO integrals (ia|jb), (ij|ab) and the kernel and
/// diagonalised densely: o^2 v^2 memory, for molecules up to a few thousand
/// occupied-virtual pairs. Throws on an unrestricted reference and when A - B
/// or the RPA matrix is not positive definite (an instability of the reference).
TDResult tddft(const Wavefunction &scf, const TDKernel &kernel, const TDOptions &opts = {});

/// Spin-summed unrelaxed difference density of a root in the MO basis of the
/// reference (n_mo x n_mo); its trace is 0.
Mat td_difference_density(const TDRoot &r, int n_occ, int n_mo);

/// AO transition density of a singlet root, sqrt(2) Co (X + Y) Cv^T, so that
/// rho_0n(r) = sum T_mn chi_m chi_n and the transition dipole is tr(T r).
Mat td_transition_density(const TDRoot &r, const Mat &Co, const Mat &Cv);

} // namespace occ::qm::cc
