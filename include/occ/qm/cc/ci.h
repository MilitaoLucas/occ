#pragma once
#include <cstdint>
#include <occ/qm/wavefunction.h>
#include <string>
#include <vector>

namespace occ::qm::cc {

/// Determinant CI over an active space of a closed-shell RHF reference (CASCI;
/// full CI when every orbital is active). Internal orbitals are doubly
/// occupied, the ones above the active space empty.
struct CIOptions {
  int n_internal{-1}; ///< doubly occupied below the active space; -1: (N - n_active_electrons) / 2
  int n_active{0};    ///< active orbitals; 0 = every orbital above the internal ones (full CI)
  int n_active_electrons{-1}; ///< -1: all electrons above the internal orbitals
  int multiplicity{1};        ///< of the roots kept; Sz = (multiplicity - 1) / 2
  int nroots{1};
  int root{0};        ///< the root whose density becomes `natural`
  double tol{1e-10};  ///< Davidson: max |H c - E c| of every kept root
  int max_iter{500};
  int max_subspace{0}; ///< 0: 6 vectors per root, at least 12; a restart keeps the last two Ritz sets
  size_t max_memory_mb{4096};
};

/// One root. Its active-space densities are in the conventions of NoSpherA2's
/// CiRdm2: g1a/g1b[t*n+u] = <a+_ts a_us>, G[((t*n+u)*n+v)*n+w] = sum_st
/// <a+_ts a+_vt a_wt a_us> (sum_tv G_ttvv = N(N-1), N the active electrons),
/// Gab the alpha-beta block <a+_ta a+_vb a_wb a_ua>, all over the active natural
/// orbitals of the selected root (those of CIResult::natural).
struct CIRoot {
  double energy{0.0}; ///< total energy
  double s2{0.0};     ///< <S^2>
  Vec c; ///< CI vector, c[ia * n_beta_strings + ib], over the canonical (input) active orbitals
  Vec g1a, g1b, G, Gab;
};

/// CASCI / FCI result. Strings are bitmasks over the active orbitals (bit t =
/// orbital t occupied). A later CASSCF needs only the roots' g1 and G (the
/// generalised Fock matrix and the orbital gradient follow from them and the
/// integrals) and U to carry the orbitals back: the RDMs here are its input.
struct CIResult {
  Wavefunction natural; ///< as CorrelatedDensity::natural: internal, active NOs, virtual
  Vec occupations;      ///< over all MOs of natural: internal 2, active NOs descending, virtual 0
  int n_internal{0}, n_active{0}, n_alpha{0}, n_beta{0};
  std::vector<uint64_t> alpha_strings, beta_strings;
  std::vector<CIRoot> roots;
  Mat U;              ///< canonical active MOs -> natural: phi_NO = phi_act U
  double e_core{0.0}; ///< nuclear repulsion + internal orbitals
  int iterations{0};
  int root{0};
};

/// The active-space Hamiltonian over fixed orbitals: core energy (nuclear
/// repulsion and internal orbitals), h_tu with the internal orbitals' Coulomb
/// and exchange folded in, and (tu|vw) at (t*n+u, v*n+w). A caller may add a
/// one-electron operator to h (an XCW perturbation) before ci_solve.
struct ActiveSpace {
  int n_internal{0}, n_active{0}, n_electrons{0};
  double e_core{0.0};
  Mat h, eri;
};

/// The integrals of an RHF reference's active space (opts: n_internal,
/// n_active, n_active_electrons), the only part that needs the engine.
ActiveSpace active_space(const Wavefunction &scf, const CIOptions &opts = {});

/// The roots of an active-space Hamiltonian, RDMs over its own (canonical)
/// orbitals; natural, occupations and U are left empty. guess: CI vectors to
/// start the Davidson from (a warm start), the lowest diagonal elements fill up.
CIResult ci_solve(const ActiveSpace &as, const CIOptions &opts = {}, const std::vector<Vec> &guess = {});

/// Energy and RDMs of any CI vector c of the active space (normalised here),
/// over its canonical orbitals: <c|H|c> + e_core, g1a, g1b, G, Gab.
CIRoot ci_state(const ActiveSpace &as, const CIOptions &opts, const Vec &c);

/// H c without the core energy, for any vector c of the active space.
Vec ci_sigma(const ActiveSpace &as, const CIOptions &opts, const Vec &c);

/// Knowles-Handy / Olsen determinant CI with a Davidson solver. Throws on an
/// unrestricted reference, more than 64 active orbitals, or no convergence.
CIResult casci(const Wavefunction &scf, const CIOptions &opts = {});

} // namespace occ::qm::cc
