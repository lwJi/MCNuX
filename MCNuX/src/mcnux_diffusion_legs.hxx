// ---------------------------------------------------------------------------
// The two-leg position update of a diffusion episode,
// specs/trapped-regime-treatment.md [MCNX-TRP-09] (:249-277), as a
// device-callable operator.
//
// This header owns: the exact split of the remaining coordinate time Dt_rem
// into the advection and free-streaming durations (diffusion_time_split), and
// the operator diffusion_legs() that executes the two legs on one packet:
//
//   advection leg       x^i <- x^i + (u^i/u^t) t_adv
//   free-streaming leg  geodesic push over t_free along n_f, the isotropic
//                       fluid-frame direction cos(theta_f) = 2 u1 - 1,
//                       phi_f = 2 pi u2, tetrad-mapped per [MCNX-PKT-04]
//   t_adv + t_free == Dt_rem, bitwise
//
// It does NOT own: the displacement sampler and the correlated-momentum law
// (mcnux_diffusion.hxx), the outgoing momentum and the exchange tally of
// [MCNX-TRP-10] (diffusion_momentum_exchange of mcnux_diffusion.hxx, which
// takes the n_f returned here and the momentum the packet entered the
// episode with — not the p this operator leaves behind), the draw map
// ([MCNX-TRP-07], diffusion_uniforms of mcnux_interactions.hxx), or any call
// site: the one production caller is the diffusion episode of EpisodeAdvance
// (mcnux_advance.hxx, [MCNX-TRP-06]), which passes the scattering cell's
// pinned u^mu, tetrad and metric and the coordinate remainder of the step.
// It draws no random number and owns no event
// counter: f_free, the atom flag and the two direction draws are arguments
// (f_free and `atom` rather than the draw P, so that a caller — and the
// self-test — can force r_d = 0).
//
// THE TIME SPLIT. The spec's durations are (1 - f_free) Dt_rem and
// f_free Dt_rem, and they must sum to exactly Dt_rem. Formed naively,
// (1 - f) dt + f dt does not sum to dt in binary64. Here
//   atom:       t_adv = 0 (literal), t_free = dt
//   otherwise:  t0 = dt - f dt,   t_free = dt - t0,   t_adv = dt - t_free
// t0 is ANY rounding of dt - f dt that lies in [0, dt]. If t0 >= dt/2 the
// second subtraction is exact (Sterbenz), so t_free = dt - t0 and the third
// returns t0. If t0 < dt/2 then t_free = fl(dt - t0) >= dt/2 and the third
// subtraction is exact (Sterbenz), so t_adv = dt - t_free exactly. Either way
// t_adv + t_free == dt bitwise and both are in [0, dt], for every
// 0 <= f_free <= 1 and finite dt >= 0.
//
// The third statement is what makes this hold on the production build. The
// two-statement form (t_adv = t0) is exact only if the product f dt is
// rounded BEFORE the subtraction; the build compiles with -ffp-contract=fast,
// which fuses "dt - f dt" into one FMA, and then t0 < dt/2 with an inexact
// t_free gives t_adv + t_free one ulp off dt (met in the first runs of the
// diffusion episode; the event-log audit's leg rule caught it). With the
// product rounded first the third statement returns t0 unchanged, so the
// unfused (constexpr) evaluation is what it always was; with the FMA it
// repairs the last bit of t_adv. No statement after the first contains a
// product, so nothing else can be fused.
//
// The price: t_free is not fl(f_free dt) but may differ from it by up to half
// an ulp of dt (ABSOLUTE, not relative to t_free) — so an f_free with
// f_free dt below half an ulp of dt gives t_free == 0 and no free leg. The
// branch is on the `atom` flag, never on f_free == 1 (the mcnux_diffusion.hxx
// rule); a continuous-branch f_free == 1 gives t_adv = dt - dt = 0 through
// the arithmetic.
//
// READINGS TAKEN (inferences from the spec text, not spec text; a later task
// that reads the spec differently must change them here, in one place):
//   * Order of the legs: advection first, then free streaming (:258, "executed
//     in this order"). Order of leg and momentum: the free leg is pushed
//     along n_f, and the [MCNX-TRP-10] outgoing direction is drawn about n_f
//     afterwards by the caller (implied by :264-272 and :281-283); n_f is
//     therefore always returned, whether or not a free leg is taken.
//   * A packet whose ADVECTED position is beyond the excursion bound of its
//     starting box, or outside the outer domain, takes no free leg, and
//     nothing is gathered on its behalf: no grid access is made for a
//     position that fails the bound (specs/particle-container-and-gpu.md
//     [MCNX-GPU-05]; mcnux_excursion.hxx), and a packet outside the domain
//     has escaped (mcnux_escape.hxx). Whether such a packet's exchange is
//     deposited is the caller's decision.
//   * The momentum of the free leg: p_i is OVERWRITTEN with the momentum
//     built from the pinned tetrad and metric of the scattering cell (the
//     frozen episode kinematics, :206-208) at fluid-frame energy nu along
//     n_f, and is then evolved by the push from the ADVECTED position. On a
//     curved metric the tetrad was built at one point and the push starts at
//     another; the momentum the episode keeps at its end is not this pushed
//     one but the redrawn p_out of diffusion_momentum_exchange
//     (mcnux_diffusion.hxx, READING TAKEN there).
//
// WHAT THE CALLER GETS BACK. x and p are in/out:
//   * no free leg (t_free == 0, or the advected position failed the bound or
//     left the domain): x is the advected position; p is NOT written — it
//     still holds the momentum the packet entered the episode with;
//   * free leg taken, outcome Within: x and p are the pushed state;
//   * free leg taken, outcome Escape or Violation: the cellwise push stopped
//     at the start of the failing sub-step (mcnux_geodesic.hxx), so x and p
//     are PARTIALLY advanced and t_free was not fully consumed — they are
//     not a completed step and must not be used as one.
// On the atom the advection update is skipped altogether, so x reaches the
// push bitwise untouched and the result is the plain geodesic push over
// Dt_rem. The starting position itself is the caller's to have checked (it
// is the position the episode gathered at).
//
// The push is geodesic_step_cellwise (the face-aware production entry point):
// the free leg is not exit-bounded and may cross cells, and the plain
// single-step RK4 is used only for exit-bounded in-cell segments.
//
// diffusion_time_split is constexpr and static_asserted below (finite cases
// only); the operator (sqrt/sin/cos, Array4 gathers) is checked by runtime
// rows 228..234 of the self-test battery (mcnux_selftest_diffusion.cxx).
// ---------------------------------------------------------------------------

#ifndef MCNUX_DIFFUSION_LEGS_HXX
#define MCNUX_DIFFUSION_LEGS_HXX

#include "mcnux_diffusion.hxx"
#include "mcnux_escape.hxx"    // outside_domain
#include "mcnux_excursion.hxx" // ExcursionBound, ExcursionCheck
#include "mcnux_geodesic.hxx"  // VertexMetricGather, geodesic_step_cellwise
#include "mcnux_tetrad.hxx"    // Tetrad, SpacetimeMetric, the PKT-04 transform

#include <AMReX_GpuQualifiers.H>

#include <type_traits>

namespace MCNuX {

// The two coordinate durations of one diffusion episode.
struct DiffusionTimeSplit {
  double t_adv;  // advection leg, the spec's (1 - f_free) Dt_rem
  double t_free; // free-streaming leg, the spec's f_free Dt_rem
};

// The exact split documented at the top of this file. Preconditions:
// 0 <= f_free <= 1, dt_rem >= 0 and finite.
constexpr DiffusionTimeSplit diffusion_time_split(double f_free, bool atom,
                                                  double dt_rem) noexcept {
  if (atom)
    return {0.0, dt_rem};
  const double t0 = dt_rem - f_free * dt_rem; // may be one fused operation
  const double t_free = dt_rem - t0;
  return {dt_rem - t_free, t_free};
}

// What the two legs did.
struct DiffusionLegs {
  // Within, or the first excursion outcome met: of the advected position, of
  // a sub-step of the push, or of the pushed end point.
  ExcursionCheck check;
  double t_adv;  // duration of the advection leg
  double t_free; // duration assigned to the free leg (see `check` for whether
                 // it was fully consumed)
  UnitVector3 n_f; // the fluid-frame free-streaming direction; always set
  double x_adv[3]; // the position after the advection leg
  bool free_leg;   // the push was entered (p was overwritten)
  // The packet is outside the outer domain: an Escape outcome, or a position
  // (advected or pushed) that is within the bound but outside the domain (a
  // ghost cell past a domain face).
  bool left_domain;
};

// The [MCNX-TRP-09] position update of one packet.
//
//   gather, bound   the metric gather and the excursion bound of the packet's
//                   starting box
//   x, p            in/out position x^i and lower momentum p_i (see the top
//                   of this file for what they hold on return)
//   u4, tet, gm, nu the frozen kinematics of the scattering cell: the fluid
//                   four-velocity u^mu, its tetrad, the spacetime metric the
//                   tetrad was built on, and the fluid-frame energy
//   f_free, atom    of diffusion_displacement()
//   u1, u2          the raw direction draws (k = 1, 2 of [MCNX-TRP-07])
//   dt_rem          the remaining coordinate time of the step
AMREX_GPU_HOST_DEVICE inline DiffusionLegs
diffusion_legs(const VertexMetricGather &gather, const ExcursionBound &bound,
               double x[3], double p[3], const double u4[4],
               const Tetrad &tet, const SpacetimeMetric &gm, double nu,
               double f_free, bool atom, double u1, double u2,
               double dt_rem) noexcept {
  DiffusionLegs r{};
  const DiffusionTimeSplit split = diffusion_time_split(f_free, atom, dt_rem);
  r.t_adv = split.t_adv;
  r.t_free = split.t_free;
  r.n_f = fluid_frame_direction(u1, u2);
  r.free_leg = false;
  r.left_domain = false;

  // Advection leg. Skipped on the atom: x is not rewritten at all.
  if (!atom)
    for (int d = 0; d < 3; ++d)
      x[d] += (u4[d + 1] / u4[0]) * split.t_adv;
  for (int d = 0; d < 3; ++d)
    r.x_adv[d] = x[d];

  // The advected position is classified before anything is gathered there.
  r.check =
      classify_position(bound, x, gather.prob_lo, gather.prob_hi, gather.dx);
  if (!r.check.within()) {
    r.left_domain = r.check.outcome == Excursion::Escape;
    return r;
  }
  if (outside_domain(x, gather.prob_lo, gather.prob_hi)) {
    r.left_domain = true;
    return r;
  }

  // Free-streaming leg; the pusher requires a positive duration.
  if (!(split.t_free > 0.0))
    return r;

  const CoordinateMomentum cm =
      transform_to_coordinate_frame(tet, gm, nu, r.n_f);
  p[0] = cm.px;
  p[1] = cm.py;
  p[2] = cm.pz;
  r.free_leg = true;
  r.check = geodesic_step_cellwise(gather, bound, x, p, split.t_free);
  // The push does not classify its own end point.
  if (r.check.within())
    r.check =
        classify_position(bound, x, gather.prob_lo, gather.prob_hi, gather.dx);
  r.left_domain =
      r.check.outcome == Excursion::Escape ||
      (r.check.within() && outside_domain(x, gather.prob_lo, gather.prob_hi));
  return r;
}

// ---------------------------------------------------------------------------
// Compile-time checks (finite values only; the operator is checked at runtime
// by rows 228..234).
// ---------------------------------------------------------------------------

static_assert(std::is_trivially_copyable<DiffusionTimeSplit>::value &&
                  std::is_trivially_copyable<DiffusionLegs>::value,
              "[MCNX-TRP-09] the leg results must be trivially copyable "
              "(returned from and stored by device kernels)");

// No generator and no draw P: the fraction, the atom flag and the two
// direction draws come in as plain arguments. No overloads.
static_assert(
    std::is_same<decltype(&diffusion_legs),
                 DiffusionLegs (*)(const VertexMetricGather &,
                                   const ExcursionBound &, double *, double *,
                                   const double *, const Tetrad &,
                                   const SpacetimeMetric &, double, double,
                                   bool, double, double,
                                   double) noexcept>::value,
    "[MCNX-TRP-09] the leg operator takes the gather, the bound, x, p, the "
    "frozen kinematics (u, tetrad, metric, nu), f_free, the atom flag, the "
    "two direction draws and Dt_rem, and nothing else");

namespace detail {

// t_adv + t_free == dt bitwise, with both durations in [0, dt].
constexpr bool time_split_sums(double f_free, bool atom, double dt) noexcept {
  const DiffusionTimeSplit s = diffusion_time_split(f_free, atom, dt);
  return s.t_adv + s.t_free == dt && s.t_adv >= 0.0 && s.t_adv <= dt &&
         s.t_free >= 0.0 && s.t_free <= dt;
}

} // namespace detail

static_assert(detail::time_split_sums(0.1, false, 0.3) &&
                  detail::time_split_sums(1.0 / 3.0, false, 0.7) &&
                  detail::time_split_sums(0.7, false, 0.1) &&
                  detail::time_split_sums(0.9, false, 1.0 / 3.0) &&
                  detail::time_split_sums(0.0, false, 0.3) &&
                  detail::time_split_sums(1.0, false, 0.3) &&
                  detail::time_split_sums(1.0, true, 0.3),
              "[MCNX-TRP-09] the two leg durations must sum to exactly "
              "Dt_rem");
static_assert(diffusion_time_split(1.0, true, 0.3).t_adv == 0.0 &&
                  diffusion_time_split(1.0, true, 0.3).t_free == 0.3 &&
                  diffusion_time_split(0.25, true, 0.3).t_adv == 0.0,
              "[MCNX-TRP-09] the atom is a pure push over Dt_rem, keyed on "
              "the atom flag alone");
static_assert(diffusion_time_split(0.0, false, 0.3).t_adv == 0.3 &&
                  diffusion_time_split(0.0, false, 0.3).t_free == 0.0 &&
                  diffusion_time_split(1.0, false, 0.3).t_adv == 0.0 &&
                  diffusion_time_split(1.0, false, 0.3).t_free == 0.3,
              "[MCNX-TRP-09] f_free = 0 is pure advection; a continuous-branch "
              "f_free = 1 has no advection time");

} // namespace MCNuX

#endif // MCNUX_DIFFUSION_LEGS_HXX
