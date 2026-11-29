#pragma once
#include <occ/gto/shell.h>
#include <occ/numint/grid_settings.h>
#include <occ/qm/cc/tddft.h>
#include <string>

namespace occ::dft {

/// The linear-response kernel of a ground-state method for occ::qm::cc::tddft:
/// its exact-exchange fraction and the adiabatic xc kernel from libxc's second
/// derivatives (fxc), evaluated on a molecular grid at the closed-shell density
/// of the orbitals handed to it, and as AO products (fxc_ao) for the
/// iterative solvers. "hf" gives exact exchange alone. LDA, GGA and global
/// hybrids are supported; range-separated and meta-GGA functionals are
/// refused (their kernels are not implemented).
occ::qm::cc::TDKernel td_kernel(const std::string &method, const gto::AOBasis &basis,
                                const occ::numint::GridSettings &grid = {});

} // namespace occ::dft
