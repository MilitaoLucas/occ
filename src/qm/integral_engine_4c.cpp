#include "detail/four_center_kernels.h"
#include <array>
#include <atomic>
#include <tbb/parallel_for.h>


namespace occ::qm {

using ShellList = std::vector<Shell>;
using AtomList = std::vector<occ::core::Atom>;
using ShellPairList = std::vector<std::vector<size_t>>;
using IntEnv = cint::IntegralEnvironment;
using ShellKind = Shell::Kind;
using Op = cint::Operator;
using occ::core::PointCharge;

Mat IntegralEngine::fock_operator(SpinorbitalKind sk,
                                  const MolecularOrbitals &mo,
                                  const Mat &Schwarz) const {
  constexpr auto R = SpinorbitalKind::Restricted;
  constexpr auto U = SpinorbitalKind::Unrestricted;
  constexpr auto G = SpinorbitalKind::General;
  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  switch (sk) {
  default:
  case R:
    if (spherical) {
      return detail::fock_operator_kernel<R, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::fock_operator_kernel<R, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }
    break;
  case U:
    if (spherical) {
      return detail::fock_operator_kernel<U, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::fock_operator_kernel<U, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }

  case G:
    if (spherical) {
      return detail::fock_operator_kernel<G, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::fock_operator_kernel<G, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }
  }
}

Mat IntegralEngine::coulomb(SpinorbitalKind sk, const MolecularOrbitals &mo,
                            const Mat &Schwarz) const {
  constexpr auto R = SpinorbitalKind::Restricted;
  constexpr auto U = SpinorbitalKind::Unrestricted;
  constexpr auto G = SpinorbitalKind::General;
  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  switch (sk) {
  default:
  case R:
    if (spherical) {
      return detail::coulomb_kernel<R, Sph>(m_env, m_aobasis, m_shellpairs, mo,
                                            m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel<R, Cart>(m_env, m_aobasis, m_shellpairs, mo,
                                             m_precision, Schwarz);
    }
    break;
  case U:
    if (spherical) {
      return detail::coulomb_kernel<U, Sph>(m_env, m_aobasis, m_shellpairs, mo,
                                            m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel<U, Cart>(m_env, m_aobasis, m_shellpairs, mo,
                                             m_precision, Schwarz);
    }

  case G:
    if (spherical) {
      return detail::coulomb_kernel<G, Sph>(m_env, m_aobasis, m_shellpairs, mo,
                                            m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel<G, Cart>(m_env, m_aobasis, m_shellpairs, mo,
                                             m_precision, Schwarz);
    }
  }
}

JKPair IntegralEngine::coulomb_and_exchange(SpinorbitalKind sk,
                                            const MolecularOrbitals &mo,
                                            const Mat &Schwarz) const {
  constexpr auto R = SpinorbitalKind::Restricted;
  constexpr auto U = SpinorbitalKind::Unrestricted;
  constexpr auto G = SpinorbitalKind::General;
  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  switch (sk) {
  default:
  case R:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel<R, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel<R, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }
    break;
  case U:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel<U, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel<U, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }

  case G:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel<G, Sph>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel<G, Cart>(
          m_env, m_aobasis, m_shellpairs, mo, m_precision, Schwarz);
    }
  }
}

namespace {
// J and K of many non-symmetric densities at once. The densities are held as one array D[(a n + b) nk + k], the
// density index fastest, so each integral updates nk contiguous values. J needs only the symmetric part
// S = D + D^T: A_pq += v S_rs, A_rs += v S_pq per unique quartet (v carrying scale / 8), J = A + A^T. K takes all 8
// permutations (ab|cd) of the quartet, K_ac += v D_bd, unsymmetrised. Densities go in blocks that keep the per-thread
// accumulators within 1 GB. With a store the first call keeps every Schwarz-significant quartet in memory (no density
// screening, so that it serves any later density) and later calls replay it instead of evaluating integrals
template <ShellKind kind>
std::vector<JKPair> jk_nonsymmetric_list(cint::IntegralEnvironment &env, const AOBasis &basis,
                                         const detail::ShellPairList &shellpairs, const std::vector<Mat> &Ds,
                                         double precision, const Mat &Schwarz, const bool exchange,
                                         NonsymmetricERIStore *store, const size_t store_bytes) {
  using Result = IntegralEngine::IntegralResult<4>;
  const int n = static_cast<int>(Ds[0].rows()), ntot = static_cast<int>(Ds.size());
  const size_t nthr = static_cast<size_t>(occ::parallel::get_num_threads());
  const size_t per = static_cast<size_t>(n) * n * sizeof(double) * (exchange ? 2 : 1) * std::max<size_t>(nthr, 1);
  const int block = std::max(1, std::min(ntot, static_cast<int>((size_t(1) << 30) / std::max<size_t>(per, 1))));
  std::vector<JKPair> out(ntot, JKPair{Mat::Zero(n, n), Mat::Zero(n, n)});
  for (int k0 = 0; k0 < ntot; k0 += block) {
    const int nk = std::min(block, ntot - k0);
    const size_t len = static_cast<size_t>(n) * n * nk;
    std::vector<double> D(len), S(len);
    for (int k = 0; k < nk; k++)
      for (int a = 0; a < n; a++)
        for (int c = 0; c < n; c++) {
          const size_t i = (static_cast<size_t>(a) * n + c) * nk + k;
          D[i] = Ds[k0 + k](a, c);
          S[i] = Ds[k0 + k](a, c) + Ds[k0 + k](c, a);
        }
    struct Acc {
      std::vector<double> J, K;
      std::vector<NonsymmetricERIStore::Rec> recs;
      std::vector<double> vals;
    };
    occ::parallel::thread_local_storage<Acc> local([len, exchange]() {
      return Acc{std::vector<double>(len, 0.0), std::vector<double>(exchange ? len : 0, 0.0), {}, {}};
    });
    auto quartet = [&D, &S, exchange, n, nk](Acc &acc, const int *bf, const int *dims, const double scale,
                                             const double *buffer) {
      double *J = acc.J.data(), *K = acc.K.data();
      auto at = [n, nk](const int a, const int b) { return (static_cast<size_t>(a) * n + b) * nk; };
      for (int f3 = 0, f0123 = 0; f3 != dims[3]; ++f3) {
        const int s = f3 + bf[3];
        for (int f2 = 0; f2 != dims[2]; ++f2) {
          const int r = f2 + bf[2];
          for (int f1 = 0; f1 != dims[1]; ++f1) {
            const int q = f1 + bf[1];
            for (int f0 = 0; f0 != dims[0]; ++f0, ++f0123) {
              const int p = f0 + bf[0];
              const double v = buffer[f0123] * scale;
              if (v == 0.0)
                continue;
              double *jpq = J + at(p, q), *jrs = J + at(r, s);
              const double *srs = S.data() + at(r, s), *spq = S.data() + at(p, q);
              for (int k = 0; k < nk; k++) {
                jpq[k] += v * srs[k];
                jrs[k] += v * spq[k];
              }
              if (!exchange)
                continue;
              const int idx[8][4] = {{p, q, r, s}, {q, p, r, s}, {p, q, s, r}, {q, p, s, r},
                                     {r, s, p, q}, {s, r, p, q}, {r, s, q, p}, {s, r, q, p}};
              for (int x = 0; x < 8; x++) {
                double *kac = K + at(idx[x][0], idx[x][2]);
                const double *dbd = D.data() + at(idx[x][1], idx[x][3]);
                for (int k = 0; k < nk; k++)
                  kac[k] += v * dbd[k];
              }
            }
          }
        }
      }
    };
    if (store && store->complete) {
      // chunks of 2048 quartets across the threads' lists, so that the replay is balanced
      std::vector<std::array<size_t, 3>> chunks;
      for (size_t l = 0; l < store->recs.size(); l++)
        for (size_t c = 0; c < store->recs[l].size(); c += 2048)
          chunks.push_back({l, c, std::min(store->recs[l].size(), c + 2048)});
      tbb::parallel_for(size_t(0), chunks.size(), [&](size_t i) {
        Acc &acc = local.local();
        const auto &ch = chunks[i];
        const double *vals = store->vals[ch[0]].data();
        for (size_t r = ch[1]; r < ch[2]; r++) {
          const auto &rc = store->recs[ch[0]][r];
          quartet(acc, rc.bf, rc.dims, rc.scale, vals + rc.off);
        }
      });
    }
    else {
      const bool record = store && !store->failed;
      std::atomic<size_t> recorded{0};
      std::atomic<bool> over{false};
      // recording screens by the Schwarz bound alone (shell-block norm 1, that of a normalised trial density), to
      // serve later densities
      Mat Dnorm = Mat::Constant(basis.size(), basis.size(), 1.0);
      if (!record) {
        Mat Dmax = Ds[k0].cwiseAbs();
        for (int k = 1; k < nk; k++)
          Dmax = Dmax.cwiseMax(Ds[k0 + k].cwiseAbs());
        Dmax = 0.5 * (Dmax + Dmax.transpose()).eval();
        Dnorm = shellblock_norm<SpinorbitalKind::Restricted, kind>(basis, Dmax);
      }
      auto f = [&](const Result &args) {
        Acc &acc = local.local();
        const int pq = (args.shell[0] == args.shell[1]) ? 1 : 2;
        const int prqs = (args.shell[0] == args.shell[2]) ? (args.shell[1] == args.shell[3] ? 1 : 2) : 2;
        const int rs = (args.shell[2] == args.shell[3]) ? 1 : 2;
        const double scale = pq * rs * prqs / 8.0;
        quartet(acc, args.bf.data(), args.dims.data(), scale, args.buffer);
        if (!record || over.load(std::memory_order_relaxed))
          return;
        const size_t cnt = static_cast<size_t>(args.dims[0]) * args.dims[1] * args.dims[2] * args.dims[3];
        if (recorded.fetch_add(cnt * sizeof(double) + sizeof(NonsymmetricERIStore::Rec)) > store_bytes) {
          over = true;
          return;
        }
        NonsymmetricERIStore::Rec rc;
        for (int c = 0; c < 4; c++) {
          rc.bf[c] = args.bf[c];
          rc.dims[c] = args.dims[c];
        }
        rc.scale = scale;
        rc.off = acc.vals.size();
        acc.vals.insert(acc.vals.end(), args.buffer, args.buffer + cnt);
        acc.recs.push_back(rc);
      };
      detail::evaluate_four_center_tbb<cint::Operator::coulomb, kind>(f, env, basis, shellpairs, Dnorm, Schwarz,
                                                                        precision);
      if (record) {
        if (over) {
          store->failed = true;
        }
        else {
          for (auto &l : local) {
            store->recs.push_back(std::move(l.recs));
            store->vals.push_back(std::move(l.vals));
          }
          store->bytes = recorded;
          store->complete = true;
        }
      }
    }
    for (const auto &l : local)
      for (int k = 0; k < nk; k++)
        for (int a = 0; a < n; a++)
          for (int c = 0; c < n; c++) {
            const size_t i = (static_cast<size_t>(a) * n + c) * nk + k;
            out[k0 + k].J(a, c) += l.J[i];
            if (exchange)
              out[k0 + k].K(a, c) += l.K[i];
          }
    for (int k = 0; k < nk; k++)
      out[k0 + k].J = (out[k0 + k].J + out[k0 + k].J.transpose()).eval();
  }
  return out;
}
} // namespace

std::vector<JKPair> IntegralEngine::coulomb_and_exchange_nonsymmetric(const std::vector<Mat> &Ds,
                                                                      const Mat &Schwarz, bool exchange,
                                                                      NonsymmetricERIStore *store,
                                                                      size_t store_bytes) const {
  if (Ds.empty())
    return {};
  if (is_spherical())
    return jk_nonsymmetric_list<ShellKind::Spherical>(m_env, m_aobasis, m_shellpairs, Ds, m_precision, Schwarz,
                                                      exchange, store, store_bytes);
  return jk_nonsymmetric_list<ShellKind::Cartesian>(m_env, m_aobasis, m_shellpairs, Ds, m_precision, Schwarz,
                                                    exchange, store, store_bytes);
}

std::vector<Mat>
IntegralEngine::coulomb_list(SpinorbitalKind sk,
                             const std::vector<MolecularOrbitals> &mos,
                             const Mat &Schwarz) const {
  constexpr auto R = SpinorbitalKind::Restricted;
  constexpr auto U = SpinorbitalKind::Unrestricted;
  constexpr auto G = SpinorbitalKind::General;
  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  switch (sk) {
  default:
  case R:
    if (spherical) {
      return detail::coulomb_kernel_list<R, Sph>(m_env, m_aobasis, m_shellpairs,
                                                 mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel_list<R, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }
    break;
  case U:
    if (spherical) {
      return detail::coulomb_kernel_list<U, Sph>(m_env, m_aobasis, m_shellpairs,
                                                 mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel_list<U, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }

  case G:
    if (spherical) {
      return detail::coulomb_kernel_list<G, Sph>(m_env, m_aobasis, m_shellpairs,
                                                 mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_kernel_list<G, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }
  }
}

std::vector<JKPair> IntegralEngine::coulomb_and_exchange_list(
    SpinorbitalKind sk, const std::vector<MolecularOrbitals> &mos,
    const Mat &Schwarz) const {
  constexpr auto R = SpinorbitalKind::Restricted;
  constexpr auto U = SpinorbitalKind::Unrestricted;
  constexpr auto G = SpinorbitalKind::General;
  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  switch (sk) {
  default:
  case R:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel_list<R, Sph>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel_list<R, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }
    break;
  case U:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel_list<U, Sph>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel_list<U, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }

  case G:
    if (spherical) {
      return detail::coulomb_and_exchange_kernel_list<G, Sph>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    } else {
      return detail::coulomb_and_exchange_kernel_list<G, Cart>(
          m_env, m_aobasis, m_shellpairs, mos, m_precision, Schwarz);
    }
  }
}

Mat IntegralEngine::fock_operator_mixed_basis(const Mat &D, const AOBasis &D_bs,
                                              bool is_shell_diagonal) {
  set_auxiliary_basis(D_bs.shells(), false);
  constexpr Op op = Op::coulomb;

  constexpr auto Sph = ShellKind::Spherical;
  constexpr auto Cart = ShellKind::Cartesian;
  bool spherical = is_spherical();
  const int nbf = m_aobasis.nbf();
  const int nsh = m_aobasis.size();
  const int nbf_aux = m_auxbasis.nbf();
  const int nsh_aux = m_auxbasis.size();
  assert(D.cols() == D.rows() && D.cols() == nbf_aux);

  // Thread-local storage for Fock matrices
  occ::parallel::thread_local_storage<Mat> F_local(Mat::Zero(nbf, nbf));

  // Thread-local storage for optimizer and buffer
  occ::parallel::thread_local_storage<occ::qm::cint::Optimizer> opt_local(
      [this]() { return occ::qm::cint::Optimizer(m_env, Op::coulomb, 4); });

  occ::parallel::thread_local_storage<std::unique_ptr<double[]>> buffer_local(
      [this]() { return std::make_unique<double[]>(m_env.buffer_size_2e()); });

  auto shell2bf = m_aobasis.first_bf();
  auto shell2bf_D = m_auxbasis.first_bf();

  // Density screening. Every contribution below is weighted by a block of D,
  // so a block that is negligible contributes nothing and the integral need
  // not be computed at all. This matters most for exactly the densities that
  // reach here: a SOAD guess is diagonal, and a superposition of atomic
  // densities is block diagonal per atom, so the overwhelming majority of
  // (s3, s4) pairs are identically zero.
  // `D` here is always a plain square in `D_bs` -- the spin blocks are
  // replicated by the caller afterwards -- so this is the per-shell-block
  // infinity norm, without the spinorbital machinery.
  Mat Dnorm(nsh_aux, nsh_aux);
  for (int s3 = 0; s3 < nsh_aux; ++s3) {
    for (int s4 = 0; s4 < nsh_aux; ++s4) {
      Dnorm(s3, s4) = D.block(shell2bf_D[s3], shell2bf_D[s4], D_bs[s3].size(),
                              D_bs[s4].size())
                          .lpNorm<Eigen::Infinity>();
    }
  }
  const double screen = m_precision;

  // Parallelize over unique shell pairs (s1,s2) with s2 ≤ s1
  size_t num_pairs = (size_t(nsh) * (nsh + 1)) / 2;

  occ::parallel::parallel_for(size_t(0), num_pairs, [&](size_t pair_idx) {
    auto &F = F_local.local();
    auto &opt = opt_local.local();
    auto &buffer = buffer_local.local();

    // Convert linear index to triangular (s1,s2) with s2 ≤ s1
    // pair_idx = s1*(s1+1)/2 + s2, so solve quadratic for s1
    size_t s1 =
        static_cast<size_t>((std::sqrt(8.0 * pair_idx + 1.0) - 1.0) / 2.0);
    size_t s2 = pair_idx - s1 * (s1 + 1) / 2;

    int bf1_first = shell2bf[s1];
    int bf2_first = shell2bf[s2];
    int n1 = m_aobasis[s1].size();
    int n2 = m_aobasis[s2].size();
    double s12_deg = (s1 == s2) ? 1.0 : 2.0;

    for (int s3 = 0; s3 < nsh_aux; ++s3) {
      int bf3_first = shell2bf_D[s3];
      int n3 = D_bs[s3].size();

      int s4_begin = is_shell_diagonal ? s3 : 0;
      int s4_fence = is_shell_diagonal ? s3 + 1 : nsh_aux;

      for (int s4 = s4_begin; s4 != s4_fence; ++s4) {
        if (Dnorm(s3, s4) < screen)
          continue;
        int bf4_first = shell2bf_D[s4];
        int n4 = D_bs[s4].size();
        double s34_deg = (s3 == s4) ? 1.0 : 2.0;

        std::array<int, 4> dims;

        // First integral: (s1 s2 | s3 s4)
        if (s3 >= s4) {
          double s1234_deg = s12_deg * s34_deg;
          std::array<int, 4> idxs{static_cast<int>(s1), static_cast<int>(s2),
                                  s3 + nsh, s4 + nsh};
          if (spherical) {
            dims = m_env.four_center_helper<op, Sph>(idxs, opt.optimizer_ptr(),
                                                     buffer.get(), nullptr);
          } else {
            dims = m_env.four_center_helper<op, Cart>(idxs, opt.optimizer_ptr(),
                                                      buffer.get(), nullptr);
          }

          if (dims[0] >= 0) {
            const auto *buf_1234 = buffer.get();
            for (auto f4 = 0, f1234 = 0; f4 != n4; ++f4) {
              const auto bf4 = f4 + bf4_first;
              for (auto f3 = 0; f3 != n3; ++f3) {
                const auto bf3 = f3 + bf3_first;
                for (auto f2 = 0; f2 != n2; ++f2) {
                  const auto bf2 = f2 + bf2_first;
                  for (auto f1 = 0; f1 != n1; ++f1, ++f1234) {
                    const auto bf1 = f1 + bf1_first;
                    const auto value = buf_1234[f1234];
                    const auto value_scal_by_deg = value * s1234_deg;
                    F(bf1, bf2) += 2.0 * D(bf3, bf4) * value_scal_by_deg;
                  }
                }
              }
            }
          }
        }

        // Second integral: (s1 s3 | s2 s4)
        std::array<int, 4> idxs{static_cast<int>(s1), s3 + nsh,
                                static_cast<int>(s2), s4 + nsh};
        if (spherical) {
          dims = m_env.four_center_helper<op, Sph>(idxs, opt.optimizer_ptr(),
                                                   buffer.get(), nullptr);
        } else {
          dims = m_env.four_center_helper<op, Cart>(idxs, opt.optimizer_ptr(),
                                                    buffer.get(), nullptr);
        }

        if (dims[0] >= 0) {
          const auto *buf_1324 = buffer.get();
          for (auto f4 = 0, f1324 = 0; f4 != n4; ++f4) {
            const auto bf4 = f4 + bf4_first;
            for (auto f2 = 0; f2 != n2; ++f2) {
              const auto bf2 = f2 + bf2_first;
              for (auto f3 = 0; f3 != n3; ++f3) {
                const auto bf3 = f3 + bf3_first;
                for (auto f1 = 0; f1 != n1; ++f1, ++f1324) {
                  const auto bf1 = f1 + bf1_first;
                  const auto value = buf_1324[f1324];
                  const auto value_scal_by_deg = value * s12_deg;
                  F(bf1, bf2) -= D(bf3, bf4) * value_scal_by_deg;
                }
              }
            }
          }
        }
      }
    }
  });

  // Reduce results from all threads
  Mat F_result = Mat::Zero(nbf, nbf);
  for (const auto &F_thread : F_local) {
    F_result += F_thread;
  }

  clear_auxiliary_basis();
  // symmetrize the result and return
  return 0.5 * (F_result + F_result.transpose());
}

Eigen::Tensor<double, 4>
IntegralEngine::four_center_integrals_tensor(const Mat &Schwarz) const {
  using Result = IntegralEngine::IntegralResult<4>;
  const size_t n_ao = nbf();
  constexpr auto op = cint::Operator::coulomb;
  auto nthreads = occ::parallel::get_num_threads();

  occ::log::info(
      "Computing AO integrals using parallel dense tensor with {} threads",
      nthreads);
  occ::log::info("AO basis size: {} functions", n_ao);
  occ::log::info(
      "Using 8-fold symmetry storage - storing only unique integrals");
  if (Schwarz.size() > 0) {
    occ::log::info("Using Schwarz screening for shell pair screening");
  }

  // Create the result tensor directly
  const Eigen::Index n_ao_idx = static_cast<Eigen::Index>(n_ao);
  Eigen::Tensor<double, 4> result(n_ao_idx, n_ao_idx, n_ao_idx, n_ao_idx);
  result.setZero();

  // Lambda function to process shell quartets and store only unique integrals
  auto f = [&result, n_ao](const Result &args) {
    // Extract integrals from buffer and store only canonical form
    for (auto f3 = 0, f0123 = 0; f3 != args.dims[3]; ++f3) {
      const auto bf3 = f3 + args.bf[3];
      for (auto f2 = 0; f2 != args.dims[2]; ++f2) {
        const auto bf2 = f2 + args.bf[2];
        for (auto f1 = 0; f1 != args.dims[1]; ++f1) {
          const auto bf1 = f1 + args.bf[1];
          for (auto f0 = 0; f0 != args.dims[0]; ++f0, ++f0123) {
            const auto bf0 = f0 + args.bf[0];
            const auto value = args.buffer[f0123];

            // Store only if significant and in canonical form
            if (std::abs(value) > 1e-12) {
              // Determine canonical ordering for 8-fold symmetry
              // Store in form where: μ <= ν and ρ <= σ and (μν) <= (ρσ)
              Eigen::Index mu = std::min(bf0, bf1);
              Eigen::Index nu = std::max(bf0, bf1);
              Eigen::Index rho = std::min(bf2, bf3);
              Eigen::Index sigma = std::max(bf2, bf3);

              // Ensure (μν) <= (ρσ) by comparing composite indices
              size_t munu = mu * n_ao + nu;
              size_t rhosigma = rho * n_ao + sigma;

              if (munu <= rhosigma) {
                result(mu, nu, rho, sigma) = value;
              } else {
                result(rho, sigma, mu, nu) = value;
              }
            }
          }
        }
      }
    }
  };

  // Execute parallel integral computation using TBB
  occ::timing::start(occ::timing::category::ints4c2e);

  // Compute density norm matrix for screening (empty for now)
  Mat Dnorm;

  if (is_spherical()) {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Spherical>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  } else {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Cartesian>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  }

  occ::timing::stop(occ::timing::category::ints4c2e);

  occ::log::info("AO integral tensor computation completed");

  return result;
}

Mat IntegralEngine::four_center_integrals_packed(const Mat &Schwarz) const {
  using Result = IntegralEngine::IntegralResult<4>;
  const size_t n_ao = nbf();
  const size_t npair = n_ao * (n_ao + 1) / 2;
  constexpr auto op = cint::Operator::coulomb;

  occ::log::info("Computing packed AO integrals ({} pairs, {} threads)", npair,
                 occ::parallel::get_num_threads());

  Mat A = Mat::Zero(static_cast<Eigen::Index>(npair),
                    static_cast<Eigen::Index>(npair));
  // Canonical pair index for a<=b: b(b+1)/2 + a.
  auto pack = [](size_t a, size_t b) {
    return (a <= b) ? (b * (b + 1) / 2 + a) : (a * (a + 1) / 2 + b);
  };

  // Each unique shell quartet is produced once, so distinct (P,Q) matrix
  // elements are written by distinct threads -> no reduction / locking needed
  // (same contract as four_center_integrals_tensor).
  auto f = [&A, &pack](const Result &args) {
    for (auto f3 = 0, f0123 = 0; f3 != args.dims[3]; ++f3) {
      const auto bf3 = f3 + args.bf[3];
      for (auto f2 = 0; f2 != args.dims[2]; ++f2) {
        const auto bf2 = f2 + args.bf[2];
        for (auto f1 = 0; f1 != args.dims[1]; ++f1) {
          const auto bf1 = f1 + args.bf[1];
          for (auto f0 = 0; f0 != args.dims[0]; ++f0, ++f0123) {
            const auto bf0 = f0 + args.bf[0];
            const auto value = args.buffer[f0123];
            if (std::abs(value) > 1e-12) {
              const Eigen::Index P =
                  static_cast<Eigen::Index>(pack(bf0, bf1));
              const Eigen::Index Q =
                  static_cast<Eigen::Index>(pack(bf2, bf3));
              A(P, Q) = value;
              A(Q, P) = value;
            }
          }
        }
      }
    }
  };

  occ::timing::start(occ::timing::category::ints4c2e);
  Mat Dnorm;
  if (is_spherical()) {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Spherical>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  } else {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Cartesian>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  }
  occ::timing::stop(occ::timing::category::ints4c2e);
  return A;
}

Eigen::Tensor<double, 4>
IntegralEngine::ao_direct_half_transform(const Mat &C,
                                         const Mat &Schwarz) const {
  using Result = IntegralEngine::IntegralResult<4>;
  constexpr auto op = cint::Operator::coulomb;
  const Eigen::Index N = static_cast<Eigen::Index>(nbf());
  const Eigen::Index nblk = C.cols();

  // Thread-local half-transformed buffers H(i, ν, ρ, σ).
  occ::parallel::thread_local_storage<Eigen::Tensor<double, 4>> H_local([&]() {
    Eigen::Tensor<double, 4> t(nblk, N, N, N);
    t.setZero();
    return t;
  });

  // Inlined contraction over the streamed shell quartets, expanding the 8-fold
  // permutational symmetry conditionally on shell equality (so each unique
  // integral contributes exactly once).
  auto f = [&](const Result &args) {
    auto &H = H_local.local();
    const int P = args.shell[0], Q = args.shell[1];
    const int R = args.shell[2], S = args.shell[3];
    const bool pq = (P != Q);
    const bool rs = (R != S);
    const bool braket = !(P == R && Q == S);

    auto add = [&](int bn, int cn, int dn, int a, double val) {
      // H(i, bn, cn, dn) += C(a, i) * val for each i in the block
      for (Eigen::Index i = 0; i < nblk; ++i)
        H(i, bn, cn, dn) += C(a, i) * val;
    };

    for (int f3 = 0, idx = 0; f3 != args.dims[3]; ++f3) {
      const int sig = f3 + args.bf[3];
      for (int f2 = 0; f2 != args.dims[2]; ++f2) {
        const int rho = f2 + args.bf[2];
        for (int f1 = 0; f1 != args.dims[1]; ++f1) {
          const int nu = f1 + args.bf[1];
          for (int f0 = 0; f0 != args.dims[0]; ++f0, ++idx) {
            const int mu = f0 + args.bf[0];
            const double val = args.buffer[idx];
            add(nu, rho, sig, mu, val);                  // (μν|ρσ)
            if (pq) add(mu, rho, sig, nu, val);          // (νμ|ρσ)
            if (rs) add(nu, sig, rho, mu, val);          // (μν|σρ)
            if (pq && rs) add(mu, sig, rho, nu, val);    // (νμ|σρ)
            if (braket) {
              add(sig, mu, nu, rho, val);                // (ρσ|μν)
              if (rs) add(rho, mu, nu, sig, val);        // (σρ|μν)
              if (pq) add(sig, nu, mu, rho, val);        // (ρσ|νμ)
              if (pq && rs) add(rho, nu, mu, sig, val);  // (σρ|νμ)
            }
          }
        }
      }
    }
  };

  occ::timing::start(occ::timing::category::ints4c2e);
  Mat Dnorm; // density screening disabled for raw transform streaming
  if (is_spherical()) {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Spherical>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  } else {
    detail::evaluate_four_center_tbb<op, Shell::Kind::Cartesian>(
        f, m_env, m_aobasis, m_shellpairs, Dnorm, Schwarz, m_precision);
  }
  occ::timing::stop(occ::timing::category::ints4c2e);

  Eigen::Tensor<double, 4> H(nblk, N, N, N);
  H.setZero();
  for (const auto &h : H_local)
    H += h;
  return H;
}

double IntegralEngine::get_integral_8fold_symmetry(
    const Eigen::Tensor<double, 4> &tensor, size_t i, size_t j, size_t k,
    size_t l, size_t n_ao) {
  // Map indices to canonical form using 8-fold symmetry
  // Canonical form: μ <= ν and ρ <= σ and (μν) <= (ρσ)
  Eigen::Index mu = std::min(i, j);
  Eigen::Index nu = std::max(i, j);
  Eigen::Index rho = std::min(k, l);
  Eigen::Index sigma = std::max(k, l);

  // Ensure (μν) <= (ρσ) by comparing composite indices
  size_t munu = mu * n_ao + nu;
  size_t rhosigma = rho * n_ao + sigma;

  if (munu <= rhosigma) {
    return tensor(mu, nu, rho, sigma);
  } else {
    return tensor(rho, sigma, mu, nu);
  }
}

} // namespace occ::qm
