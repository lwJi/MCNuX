#ifndef MCNUX_TMUNU_HXX
#define MCNUX_TMUNU_HXX

// Arithmetic core of the optional MC radiation stress-energy estimator.
//
// Governing spec: [MCNX-HYD-06] of specs/hydro-coupling-source-terms.md
// (closed forms: its Verification item "Tmunu closed forms").
//
// What this header owns:
//   * StressEnergy — the ten independent components of the symmetric
//     COVARIANT tensor q_{mu nu}, in the order tt; tx, ty, tz; xx, xy, xz,
//     yy, yz, zz (the spatial order of SpatialMetric, mcnux_tetrad.hxx, and
//     of the TmunuBaseX targets eTtt / eTti / eTij).
//   * lower_time_momentum — p_t = -alpha^2 p^t + beta^i p_i.
//   * tmunu_packet_contribution / tmunu_accumulate — one packet's
//     contribution to the cell value
//
//         q_{mu nu}(c) = (1/dV) sum_{k in c} N_k p_{mu,k} p_{nu,k}
//                                            / (sqrt(gamma) alpha p_k^t)
//
//     The indices on p in the numerator are LOWER, p_mu = (p_t, p_i); the
//     p^t in the denominator is UPPER. p_t is built from the SAME p^t that
//     sits in the denominator (it is an argument, never recomputed here).
//     alpha is the LAPSE (sqrt(gamma) alpha = sqrt(-g)).
//   * cell_to_vertex_average — the corpus-derived 8-point cell-to-vertex
//     average, the unweighted mean over the eight cells sharing a vertex,
//
//         eT(v) += sum_{d in {0,1}^3} q(v - d) / 8
//
//     The functions return the average; the caller does `eT += result`.
//
// What this header does NOT decide (open for the scheduled contributor):
//   * the evaluation point of sqrt(gamma), alpha and p^t (packet position,
//     cell centre, which time level) — every one of them is an ARGUMENT;
//   * the boundary-vertex policy and the cell/vertex index convention — the
//     average takes its eight cell values explicitly and makes no grid,
//     index or boundary decision.
//
// Summation order of the average is load-bearing: a balanced pairwise tree
// ((a+b)+(c+d)) + ((e+f)+(g+h)), then * 0.125. For eight equal inputs every
// partial sum is a power-of-two multiple of the input, so the result is the
// input bit for bit ("a uniform q gives eT(v) = q exactly"), also when the
// caller's `eT += result` is fused into one FMA. A sequential sum, or a sum
// of eight q/8 terms, rounds at the 3x / 5x / 7x partial sums and breaks
// that closed form. Do not reorder.
//
// Do NOT confuse the estimator with arXiv:1806.02349 Eq. 16: that is a
// spectral fit. The estimator restated here is arXiv:1708.08452 Eq. 16,
// index-lowered because TmunuBaseX carries covariant components.
//
// Deliberately free of cctk.h, AMReX and CarpetX includes; it includes only
// mcnux_units.hxx and mcnux_tetrad.hxx. Everything is plain constexpr
// (already device-callable), with no sqrt on any production path. The
// static_asserts at the bottom use dyadic O(1) fixtures only and never feed
// a NaN through constexpr code; the runtime half is rows 247..250 of the
// unit self-test battery (mcnux_selftest_tmunu.cxx).

#include "mcnux_tetrad.hxx" // p_t_closure_with, detail::csqrt (fixtures only)
#include "mcnux_units.hxx"  // detail::cabs, detail::approx_eq

namespace MCNuX {

// The ten independent components of a symmetric covariant rank-2 tensor.
struct StressEnergy {
  double tt;
  double tx, ty, tz;
  double xx, xy, xz, yy, yz, zz;
};

inline constexpr int stress_energy_num_components = 10;

// Component (mu, nu) of the symmetric tensor, mu, nu in 0..3 (0 = t). The
// tensor is symmetric by construction: both orders read the same stored
// slot. An out-of-range index returns 0.
constexpr double stress_energy_component(const StressEnergy &q, int mu,
                                         int nu) noexcept {
  const int a = mu < nu ? mu : nu;
  const int b = mu < nu ? nu : mu;
  if (a == 0)
    return b == 0 ? q.tt : b == 1 ? q.tx : b == 2 ? q.ty : b == 3 ? q.tz : 0.0;
  if (a == 1)
    return b == 1 ? q.xx : b == 2 ? q.xy : b == 3 ? q.xz : 0.0;
  if (a == 2)
    return b == 2 ? q.yy : b == 3 ? q.yz : 0.0;
  if (a == 3)
    return b == 3 ? q.zz : 0.0;
  return 0.0;
}

// p_t = -alpha^2 p^t + beta^i p_i, with p_i covariant and beta^i
// contravariant (no index raising). Same argument style as
// fluid_frame_energy (mcnux_interactions.hxx), which keeps its own inline
// copy on purpose: sharing it would move bitwise goldens under FMA fusion.
constexpr double lower_time_momentum(double alpha, const double beta_up[3],
                                     const double p_cov[3],
                                     double p_t_up) noexcept {
  return -alpha * alpha * p_t_up + beta_up[0] * p_cov[0] +
         beta_up[1] * p_cov[1] + beta_up[2] * p_cov[2];
}

// The weight common to all ten components: N / (sqrt(gamma) alpha p^t dV).
constexpr double tmunu_packet_weight(double N, double alpha, double sqrt_gamma,
                                     double p_t_up, double dV) noexcept {
  return N / (sqrt_gamma * alpha * p_t_up * dV);
}

// One packet's contribution N p_mu p_nu / (sqrt(gamma) alpha p^t dV) to the
// cell value q_{mu nu}(c). The weight is formed once and multiplies the ten
// products p_mu p_nu.
constexpr StressEnergy
tmunu_packet_contribution(double N, double alpha, double sqrt_gamma,
                          const double beta_up[3], const double p_cov[3],
                          double p_t_up, double dV) noexcept {
  const double w = tmunu_packet_weight(N, alpha, sqrt_gamma, p_t_up, dV);
  const double pt = lower_time_momentum(alpha, beta_up, p_cov, p_t_up);
  const double px = p_cov[0];
  const double py = p_cov[1];
  const double pz = p_cov[2];
  return {w * (pt * pt), w * (pt * px), w * (pt * py), w * (pt * pz),
          w * (px * px), w * (px * py), w * (px * pz), w * (py * py),
          w * (py * pz), w * (pz * pz)};
}

// Component-wise q += dq.
constexpr void stress_energy_add(StressEnergy &q,
                                 const StressEnergy &dq) noexcept {
  q.tt += dq.tt;
  q.tx += dq.tx;
  q.ty += dq.ty;
  q.tz += dq.tz;
  q.xx += dq.xx;
  q.xy += dq.xy;
  q.xz += dq.xz;
  q.yy += dq.yy;
  q.yz += dq.yz;
  q.zz += dq.zz;
}

// Accumulate one packet into a cell value: q += the packet's contribution
// (the per-cell sum over contained packets of [MCNX-HYD-06]).
constexpr void tmunu_accumulate(StressEnergy &q, double N, double alpha,
                                double sqrt_gamma, const double beta_up[3],
                                const double p_cov[3], double p_t_up,
                                double dV) noexcept {
  stress_energy_add(q, tmunu_packet_contribution(N, alpha, sqrt_gamma, beta_up,
                                                 p_cov, p_t_up, dV));
}

// The 8-point cell-to-vertex average of one scalar: the unweighted mean of
// the eight cell values adjacent to a vertex, by the balanced pairwise tree
// of the banner. The order of the eight values is the caller's; the mean is
// symmetric in them up to rounding, and exact for eight equal values.
constexpr double cell_to_vertex_average(const double q[8]) noexcept {
  const double s01 = q[0] + q[1];
  const double s23 = q[2] + q[3];
  const double s45 = q[4] + q[5];
  const double s67 = q[6] + q[7];
  const double lo = s01 + s23;
  const double hi = s45 + s67;
  return (lo + hi) * 0.125;
}

// The same average applied to each of the ten components.
constexpr StressEnergy
cell_to_vertex_average(const StressEnergy q[8]) noexcept {
  const double tt[8] = {q[0].tt, q[1].tt, q[2].tt, q[3].tt,
                        q[4].tt, q[5].tt, q[6].tt, q[7].tt};
  const double tx[8] = {q[0].tx, q[1].tx, q[2].tx, q[3].tx,
                        q[4].tx, q[5].tx, q[6].tx, q[7].tx};
  const double ty[8] = {q[0].ty, q[1].ty, q[2].ty, q[3].ty,
                        q[4].ty, q[5].ty, q[6].ty, q[7].ty};
  const double tz[8] = {q[0].tz, q[1].tz, q[2].tz, q[3].tz,
                        q[4].tz, q[5].tz, q[6].tz, q[7].tz};
  const double xx[8] = {q[0].xx, q[1].xx, q[2].xx, q[3].xx,
                        q[4].xx, q[5].xx, q[6].xx, q[7].xx};
  const double xy[8] = {q[0].xy, q[1].xy, q[2].xy, q[3].xy,
                        q[4].xy, q[5].xy, q[6].xy, q[7].xy};
  const double xz[8] = {q[0].xz, q[1].xz, q[2].xz, q[3].xz,
                        q[4].xz, q[5].xz, q[6].xz, q[7].xz};
  const double yy[8] = {q[0].yy, q[1].yy, q[2].yy, q[3].yy,
                        q[4].yy, q[5].yy, q[6].yy, q[7].yy};
  const double yz[8] = {q[0].yz, q[1].yz, q[2].yz, q[3].yz,
                        q[4].yz, q[5].yz, q[6].yz, q[7].yz};
  const double zz[8] = {q[0].zz, q[1].zz, q[2].zz, q[3].zz,
                        q[4].zz, q[5].zz, q[6].zz, q[7].zz};
  return {cell_to_vertex_average(tt), cell_to_vertex_average(tx),
          cell_to_vertex_average(ty), cell_to_vertex_average(tz),
          cell_to_vertex_average(xx), cell_to_vertex_average(xy),
          cell_to_vertex_average(xz), cell_to_vertex_average(yy),
          cell_to_vertex_average(yz), cell_to_vertex_average(zz)};
}

// ---------------------------------------------------------------------------
// Compile-time verification — [MCNX-HYD-06] on exact binary-fraction O(1)
// inputs, so every `==` below is exact. No NaN ever enters constexpr code.
// ---------------------------------------------------------------------------

namespace detail {

// Exact equality of all ten components.
constexpr bool stress_energy_equal(const StressEnergy &a,
                                   const StressEnergy &b) noexcept {
  return a.tt == b.tt && a.tx == b.tx && a.ty == b.ty && a.tz == b.tz &&
         a.xx == b.xx && a.xy == b.xy && a.xz == b.xz && a.yy == b.yy &&
         a.yz == b.yz && a.zz == b.zz;
}

// Shifted fixture: N = 3, alpha = 0.5, sqrt(gamma) = 2, beta^i = (0.25,
// -0.5, -1), p_i = (0.5, -1.25, 0.75), p^t = 2, dV = 4. Then
//   p_t    = -0.25 * 2 + (0.125 + 0.625 - 0.75) = -0.5
//   weight = 3 / (2 * 0.5 * 2 * 4)              = 0.375
// (an arithmetic fixture: p^t is not the null closure of p_i here).
inline constexpr double tmunufix_N = 3.0;
inline constexpr double tmunufix_alpha = 0.5;
inline constexpr double tmunufix_sqrtg = 2.0;
inline constexpr double tmunufix_beta[3] = {0.25, -0.5, -1.0};
inline constexpr double tmunufix_p[3] = {0.5, -1.25, 0.75};
inline constexpr double tmunufix_pt_up = 2.0;
inline constexpr double tmunufix_dV = 4.0;

inline constexpr StressEnergy tmunufix_q = tmunu_packet_contribution(
    tmunufix_N, tmunufix_alpha, tmunufix_sqrtg, tmunufix_beta, tmunufix_p,
    tmunufix_pt_up, tmunufix_dV);

// Minkowski null fixture: alpha = sqrt(gamma) = 1, beta = 0, p_i = (0.75, 1,
// 0), p^t = 1.25 (a 3-4-5 triple, so the null closure is exact), N = 2,
// dV = 0.5: weight = 2 / (1.25 * 0.5) = 3.2 (not dyadic; only identities
// that are exact for any weight are asserted with ==).
inline constexpr double tmunuflat_beta[3] = {0.0, 0.0, 0.0};
inline constexpr double tmunuflat_p[3] = {0.75, 1.0, 0.0};
inline constexpr double tmunuflat_pt_up = 1.25;

inline constexpr StressEnergy tmunuflat_q = tmunu_packet_contribution(
    2.0, 1.0, 1.0, tmunuflat_beta, tmunuflat_p, tmunuflat_pt_up, 0.5);

// The null closure of the Minkowski fixture's p_i (csqrt: compile-time
// predicates only).
constexpr double tmunuflat_closure() noexcept {
  return p_t_closure_with(tmunuflat_p[0], tmunuflat_p[1], tmunuflat_p[2],
                          InverseSpatialMetric{1.0, 0.0, 0.0, 1.0, 0.0, 1.0,
                                               1.0},
                          1.0, [](double v) { return csqrt(v); });
}

// Accumulating the shifted fixture twice into a zero cell.
constexpr StressEnergy tmunufix_accumulated_twice() noexcept {
  StressEnergy q{};
  for (int n = 0; n < 2; ++n)
    tmunu_accumulate(q, tmunufix_N, tmunufix_alpha, tmunufix_sqrtg,
                     tmunufix_beta, tmunufix_p, tmunufix_pt_up, tmunufix_dV);
  return q;
}

// Eight equal cell values.
constexpr double tmunufix_uniform_average(double q) noexcept {
  const double cells[8] = {q, q, q, q, q, q, q, q};
  return cell_to_vertex_average(cells);
}

constexpr StressEnergy
tmunufix_uniform_average(const StressEnergy &q) noexcept {
  const StressEnergy cells[8] = {q, q, q, q, q, q, q, q};
  return cell_to_vertex_average(cells);
}

// The ramp 1..8 (mean 4.5).
inline constexpr double tmunufix_ramp[8] = {1.0, 2.0, 3.0, 4.0,
                                            5.0, 6.0, 7.0, 8.0};

// Dyadic linear field q = 1 + 2 x - 0.5 y + 0.25 z.
constexpr double tmunufix_linear(double x, double y, double z) noexcept {
  return 1.0 + 2.0 * x - 0.5 * y + 0.25 * z;
}

// Its 8-point average at the vertex (x, y, z) of a grid of spacing h: the
// eight adjacent cell centres are at (x -+ h/2, y -+ h/2, z -+ h/2).
constexpr double tmunufix_linear_average(double x, double y, double z,
                                         double h) noexcept {
  double cells[8] = {};
  for (int d = 0; d < 8; ++d) {
    const double sx = (d & 1) ? -0.5 : 0.5;
    const double sy = (d & 2) ? -0.5 : 0.5;
    const double sz = (d & 4) ? -0.5 : 0.5;
    cells[d] = tmunufix_linear(x + sx * h, y + sy * h, z + sz * h);
  }
  return cell_to_vertex_average(cells);
}

} // namespace detail

// Time lowering: nonzero shift, and Minkowski p_t = -p^t.
static_assert(lower_time_momentum(detail::tmunufix_alpha, detail::tmunufix_beta,
                                  detail::tmunufix_p,
                                  detail::tmunufix_pt_up) == -0.5,
              "p_t = -alpha^2 p^t + beta^i p_i on the shifted fixture");
static_assert(lower_time_momentum(1.0, detail::tmunuflat_beta,
                                  detail::tmunuflat_p,
                                  detail::tmunuflat_pt_up) ==
                  -detail::tmunuflat_pt_up,
              "on Minkowski p_t = -p^t");
// The shift term alone (p^t = 0 is an arithmetic probe of the helper only;
// it never reaches a division): beta^i p_i of the shifted fixture.
static_assert(lower_time_momentum(1.0, detail::tmunufix_beta,
                                  detail::tmunufix_p, 0.0) == 0.0,
              "beta^i p_i of the shifted fixture is 0.125 + 0.625 - 0.75");

// The common weight N / (sqrt(gamma) alpha p^t dV).
static_assert(tmunu_packet_weight(detail::tmunufix_N, detail::tmunufix_alpha,
                                  detail::tmunufix_sqrtg,
                                  detail::tmunufix_pt_up,
                                  detail::tmunufix_dV) == 0.375,
              "weight = N / (sqrt(gamma) alpha p^t dV)");

// The one-packet value, all ten components, exact: weight 0.375,
// p_mu = (-0.5, 0.5, -1.25, 0.75).
static_assert(detail::stress_energy_equal(
                  detail::tmunufix_q,
                  StressEnergy{0.09375, -0.09375, 0.234375, -0.140625, 0.09375,
                               -0.234375, 0.140625, 0.5859375, -0.3515625,
                               0.2109375}),
              "q_{mu nu} = N p_mu p_nu / (sqrt(gamma) alpha p^t dV)");

// The denominator carries the UPPER p^t and the numerator the LOWER p_t: on
// Minkowski q_tt = N p^t / dV (one power of p^t cancels) at machine tier.
static_assert(detail::approx_eq(detail::tmunuflat_q.tt, 2.0 * 1.25 / 0.5,
                                detail::rtol_machine),
              "on Minkowski q_tt = N p^t / dV");
// ... and q_ti = -N p_i / dV.
static_assert(detail::approx_eq(detail::tmunuflat_q.tx, -2.0 * 0.75 / 0.5,
                                detail::rtol_machine) &&
                  detail::approx_eq(detail::tmunuflat_q.ty, -2.0 * 1.0 / 0.5,
                                    detail::rtol_machine) &&
                  detail::tmunuflat_q.tz == 0.0,
              "on Minkowski q_ti = -N p_i / dV");
// The 3-4-5 fixture is the null closure of its p_i ...
static_assert(detail::approx_eq(detail::tmunuflat_closure(),
                                detail::tmunuflat_pt_up, detail::rtol_machine),
              "the Minkowski fixture's p^t is the null closure of its p_i");
// ... so the estimator is trace-free there: eta^{mu nu} q_{mu nu} = 0 (the
// products 1.5625 = 0.5625 + 1 are exact, hence so is the cancellation up
// to the one rounding of each weighted product).
static_assert(detail::approx_eq(detail::tmunuflat_q.xx + detail::tmunuflat_q.yy +
                                    detail::tmunuflat_q.zz,
                                detail::tmunuflat_q.tt, detail::rtol_machine),
              "a null packet on Minkowski gives a trace-free q_{mu nu}");

// Symmetry by construction: both index orders read one stored slot, and the
// accessor maps every pair onto the ten-component layout.
static_assert(stress_energy_component(detail::tmunufix_q, 0, 0) ==
                      detail::tmunufix_q.tt &&
                  stress_energy_component(detail::tmunufix_q, 0, 2) ==
                      detail::tmunufix_q.ty &&
                  stress_energy_component(detail::tmunufix_q, 2, 0) ==
                      detail::tmunufix_q.ty &&
                  stress_energy_component(detail::tmunufix_q, 1, 3) ==
                      detail::tmunufix_q.xz &&
                  stress_energy_component(detail::tmunufix_q, 3, 1) ==
                      detail::tmunufix_q.xz &&
                  stress_energy_component(detail::tmunufix_q, 3, 2) ==
                      detail::tmunufix_q.yz &&
                  stress_energy_component(detail::tmunufix_q, 3, 3) ==
                      detail::tmunufix_q.zz,
              "q_{mu nu} is symmetric and laid out tt; ti; ij");

// Accumulation is the per-cell packet sum: two identical packets give twice
// the one-packet value (exact, dyadic).
static_assert(detail::stress_energy_equal(
                  detail::tmunufix_accumulated_twice(),
                  StressEnergy{0.1875, -0.1875, 0.46875, -0.28125, 0.1875,
                               -0.46875, 0.28125, 1.171875, -0.703125,
                               0.421875}),
              "tmunu_accumulate sums packet contributions into the cell");

// The 8-point average of a uniform field is the field, bit for bit — also
// for non-dyadic values (the balanced tree; see the banner).
static_assert(detail::tmunufix_uniform_average(0.1) == 0.1 &&
                  detail::tmunufix_uniform_average(-0.7) == -0.7 &&
                  detail::tmunufix_uniform_average(1.0 / 3.0) == 1.0 / 3.0 &&
                  detail::tmunufix_uniform_average(2.5) == 2.5,
              "a uniform q gives eT(v) = q exactly");
static_assert(detail::stress_energy_equal(
                  detail::tmunufix_uniform_average(detail::tmunuflat_q),
                  detail::tmunuflat_q),
              "a uniform q_{mu nu} gives eT(v) = q exactly, all components");

// The 8-point average is the plain mean: 1..8 average to 4.5.
static_assert(detail::tmunufix_uniform_average(0.0) == 0.0, "mean of zeros");
static_assert(cell_to_vertex_average(detail::tmunufix_ramp) == 4.5,
              "the 8-point average is the unweighted mean");

// A field linear in the coordinates is reproduced exactly at vertices.
static_assert(detail::tmunufix_linear_average(0.5, 0.75, 0.25, 0.25) ==
                      detail::tmunufix_linear(0.5, 0.75, 0.25) &&
                  detail::tmunufix_linear_average(-1.0, 2.0, 0.5, 0.5) ==
                      detail::tmunufix_linear(-1.0, 2.0, 0.5) &&
                  detail::tmunufix_linear_average(0.0, 0.0, 0.0, 0.125) == 1.0,
              "the 8-point mean is exact for a linear q");

} // namespace MCNuX

#endif // MCNUX_TMUNU_HXX
