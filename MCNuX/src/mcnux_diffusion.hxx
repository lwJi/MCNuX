// ---------------------------------------------------------------------------
// The two-branch diffusion displacement law of
// specs/trapped-regime-treatment.md [MCNX-TRP-08] (:219-247; the admissible
// numerical inversion is restated at :426-428), as pure device-callable math.
//
// This header owns: the zero-scattering probability p_ns, the cumulative
// diffusion kernel F and its complement G = 1 - F, the causal bound r~_max,
// the continuous-branch inversion, and the single-draw sampler
// diffusion_displacement() that returns the fluid-frame displacement r_d, its
// scaled form r~ and the free-streaming fraction f_free = r_d/Dt'_rem of
// [MCNX-TRP-09] (:252-256).
//
//   p_ns = exp(-kappa_s' Dt'_rem)
//   f(r~) = (4/sqrt(pi)) r~^2 exp(-r~^2),  r~ = r_d sqrt(3 kappa_s'/(4 Dt'_rem))
//   F(x)  = erf(x) - (2/sqrt(pi)) x exp(-x^2)
//   P <  1 - p_ns : continuous branch, F(r~) = P F(r~_max)/(1 - p_ns)
//   P >= 1 - p_ns : no-scatter atom, r_d = Dt'_rem (r~ = r~_max, f_free = 1)
//   r~_max = sqrt(3 kappa_s' Dt'_rem/4)
//
// kappa_s' and Dt'_rem are in MUTUALLY CONSISTENT (code) units; only their
// product a = kappa_s' Dt'_rem enters the distribution. Preconditions:
// P in [0, 1), kappa_s' >= 0, Dt'_rem >= 0 and finite.
//
// It also owns the correlated-momentum law of [MCNX-TRP-10] (:279-321): the
// 21-value calibrated table B(f_free) with linear interpolation in f_free,
// the polar-angle law, the atom pin, and the construction of the outgoing
// fluid-frame unit direction about the free-streaming direction n_f.
//
//   cos(theta2) = B - (1 + B) ((B - 1)/(B + 1))^r,  B = B(f_free)
//   phi2 = 2 pi u_phi
//   n_out = sin(theta2) (cos(phi2) e1 + sin(phi2) e2) + cos(theta2) n_f
//   atom (the no-scatter atom of [MCNX-TRP-08]): n_out = n_f, cos(theta2) = 1,
//   exactly, whatever r and u_phi are
//
// AZIMUTH CONVENTION (a free choice of this code that golden data freezes;
// the spec fixes only that phi2 is uniform): (e1, e2, n_f) is the
// right-handed orthonormal basis of Duff et al. 2017 ("Building an
// Orthonormal Basis, Revisited", JCGT 6(1)), with n_f = (x, y, z):
//   sigma = (z < 0 ? -1 : +1),  a = -1/(sigma + z),  b = x y a
//   e1 = (1 + sigma x^2 a, sigma b, -sigma x)
//   e2 = (b, sigma + y^2 a, -y)
// It is branch-free apart from the sign, needs no normalisation, is finite at
// both poles, and gives e1 = +x, e2 = +y at n_f = +z (e1 = +x, e2 = -y at
// n_f = -z). phi2 is measured from e1 towards e2.
//
// Nothing here draws a random number: every uniform draw (P of the
// displacement; r and u_phi of the momentum) is passed in as a plain double
// (the mcnux_tetrad.hxx convention), and the branches are comparisons on
// them. The two-leg position update of [MCNX-TRP-09] is diffusion_legs() of
// mcnux_diffusion_legs.hxx (which includes this header). The one production
// caller of the sampler, the legs and the outgoing-momentum operator is the
// diffusion episode of EpisodeAdvance (mcnux_advance.hxx; [MCNX-TRP-06],
// [MCNX-TRP-07]: the hand-off after a performed scattering, the five draws
// and the call site), in this order: diffusion_uniforms,
// diffusion_displacement, diffusion_legs, diffusion_momentum_exchange.
//
// OUTGOING MOMENTUM AND EXCHANGE ([MCNX-TRP-10] :313-321). The operator
// diffusion_momentum_exchange() composes three existing pieces and adds no
// formula of its own: the direction law above, the [MCNX-PKT-04] tetrad
// transform of nu (1, n_out) (transform_to_coordinate_frame of
// mcnux_tetrad.hxx) and the ledger's scattering row (scattering_delta of
// mcnux_srcterms.hxx, specs/hydro-coupling-source-terms.md:117):
//   p_out = T(tetrad, metric; nu, n_out)        -> (p^t, p_i)
//   delta = N (p_out - p_in), dL = 0            one effective scattering
// The tetrad and the metric are the PINNED ones of the scattering cell (the
// frozen episode kinematics, :206-210), built by the caller and passed in;
// the nu-recovery and null identities hold against that metric and that
// four-velocity only, never against a metric gathered where the legs left
// the packet. The operator writes no packet state and takes no weight it
// could change and no species at all: the caller overwrites p with p_out
// after the delta is formed (as the discrete scatter site does), and weight
// and species are untouched by construction. It does not read the outcome of
// the position legs; whether an episode whose legs left the excursion bound
// or the domain deposits its exchange is the caller's decision.
//
// READING TAKEN (an inference from the spec text, not spec text; the spec
// says only that the net exchange of the episode is one effective
// scattering): p_in is the momentum the packet ENTERED the episode with,
// together with its own p^t — at the call site (EpisodeAdvance), the outgoing
// momentum of the scattering that triggered the hand-off, at the scattering
// cell. It
// is NOT the momentum the free-streaming leg leaves behind: geodesic
// propagation is not a fluid exchange (hydro-coupling-source-terms.md:119),
// so the tally carries no push term, and the packet's final momentum is the
// redrawn p_out, not the pushed one. p_in and its p^t are explicit arguments
// so that this choice is made, and can be changed, at the call site alone.
//
// The displacement functions are not constexpr (std::erf, std::erfc,
// std::exp, std::expm1, std::sqrt), so their checks are runtime rows 204..215
// of the self-test battery (mcnux_selftest_diffusion.cxx). Of the momentum
// law only B(f_free) is constexpr (its 21 nodes and its clamp are
// static_asserted at the end); the polar-angle law and the direction
// (std::pow, std::sqrt, std::sin, std::cos) are checked by runtime rows
// 216..226; the outgoing-momentum operator by runtime rows 235..239. The
// remaining static_asserts pin the layouts and the signatures.
//
// Deliberately free of cctk.h, AMReX, and CarpetX includes.
// ---------------------------------------------------------------------------

#ifndef MCNUX_DIFFUSION_HXX
#define MCNUX_DIFFUSION_HXX

#include "mcnux_srcterms.hxx" // LedgerDelta, scattering_delta
#include "mcnux_tetrad.hxx"
#include "mcnux_units.hxx"

#include <cmath>
#include <type_traits>

namespace MCNuX {

namespace detail {

// 2/sqrt(pi) as a mathematical constant (the note at detail::pi in
// mcnux_tetrad.hxx): correctly rounded binary64 value.
inline constexpr double two_over_sqrt_pi = 1.12837916709551257390;

// Below this argument F is evaluated by its power series, at and above it by
// the closed form. The closed form subtracts two terms of size ~x while
// F ~ (4/(3 sqrt(pi))) x^3, so its relative accuracy degrades as x^-2.
inline constexpr double diffusion_series_switch = 0.5;

// Number of series terms beyond the leading one: at x = 0.5 the first
// neglected term is below 1e-22 relative to the leading one.
inline constexpr int diffusion_series_terms = 16;

// Fixed cap of the bracketed inversion. Bisection of a bracket of width <= 8
// reaches adjacent doubles in fewer steps than this for every root that is
// not subnormal; the loop also stops as soon as the midpoint is an endpoint.
inline constexpr int diffusion_bisection_cap = 64;

} // namespace detail

// p_ns = exp(-a), the probability of zero scatterings over the remainder,
// a = kappa_s' Dt'_rem.
MCNUX_HOST_DEVICE inline double diffusion_p_ns(double a) noexcept {
  return std::exp(-a);
}

// 1 - p_ns = -expm1(-a), the mass of the continuous branch and the branch
// threshold on P. The single definition of the threshold: the sampler and the
// self-test fixtures both take it from here.
MCNUX_HOST_DEVICE inline double diffusion_scatter_mass(double a) noexcept {
  return -std::expm1(-a);
}

// r~_max = sqrt(3 a/4), the image of the light-travel bound r_d <= Dt'_rem.
MCNUX_HOST_DEVICE inline double diffusion_rtilde_max(double a) noexcept {
  return std::sqrt(0.75 * a);
}

// F(x) = erf(x) - (2/sqrt(pi)) x exp(-x^2) for x >= 0. F(0) is exactly 0.
// Below the switch point the alternating series
//   F(x) = (4/sqrt(pi)) x^3 sum_n (-1)^n x^(2n) / (n! (2n + 3))
// is summed with a fixed term count.
MCNUX_HOST_DEVICE inline double diffusion_F(double x) noexcept {
  if (x < detail::diffusion_series_switch) {
    const double x2 = x * x;
    double term = 1.0;
    double sum = 1.0 / 3.0;
    for (int n = 1; n <= detail::diffusion_series_terms; ++n) {
      term *= -x2 / double(n);
      sum += term / double(2 * n + 3);
    }
    return 2.0 * detail::two_over_sqrt_pi * x * x2 * sum;
  }
  return std::erf(x) - detail::two_over_sqrt_pi * x * std::exp(-x * x);
}

// G(x) = 1 - F(x) = erfc(x) + (2/sqrt(pi)) x exp(-x^2): a sum of positive
// terms, accurate to a relative error in the tail where 1 - F cancels.
MCNUX_HOST_DEVICE inline double diffusion_G(double x) noexcept {
  return std::erfc(x) + detail::two_over_sqrt_pi * x * std::exp(-x * x);
}

// The continuous branch: the r~ in [0, r~_max] with
// F(r~) = P F(r~_max)/(1 - p_ns), for 0 <= P < 1 - p_ns (so a > 0). Absolute
// error <= 1e-12 in r~ ([MCNX-TRP-08]).
//
// The equation is solved in the space where its target is well conditioned:
// for a target T = P F(r~_max)/(1 - p_ns) <= 1/2 as F(x) = T, otherwise as
// G(x) = C with
//   C = 1 - T = [ (1 - P) - p_ns + P G(r~_max) ] / (1 - p_ns),
// formed from non-negative pieces — 1 - T itself, or (q - P + ...)/q, loses
// the bound for P -> 1 - p_ns at large a. F(1.1) > 1/2 > F(1), and every
// double P < 1 has 1 - P >= 2^-53, where G's root is below 6.3; hence the
// brackets.
MCNUX_HOST_DEVICE inline double diffusion_invert(double P, double a) noexcept {
  const double q = diffusion_scatter_mass(a);
  const double x_max = diffusion_rtilde_max(a);
  const double T = P * diffusion_F(x_max) / q;
  if (!(T > 0.0))
    return 0.0;

  double lo, hi;
  if (T <= 0.5) {
    lo = 0.0;
    hi = x_max < 1.1 ? x_max : 1.1;
    for (int it = 0; it < detail::diffusion_bisection_cap; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (mid <= lo || mid >= hi)
        break;
      if (diffusion_F(mid) < T)
        lo = mid;
      else
        hi = mid;
    }
  } else {
    const double tail = (1.0 - P) - diffusion_p_ns(a);
    const double C = ((tail > 0.0 ? tail : 0.0) + P * diffusion_G(x_max)) / q;
    lo = 1.0;
    hi = x_max < 8.0 ? x_max : 8.0;
    if (hi < lo)
      hi = lo;
    for (int it = 0; it < detail::diffusion_bisection_cap; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (mid <= lo || mid >= hi)
        break;
      if (diffusion_G(mid) > C)
        lo = mid;
      else
        hi = mid;
    }
  }
  const double x = 0.5 * (lo + hi);
  return x < x_max ? x : x_max;
}

// One sampled displacement.
struct DiffusionDisplacement {
  double r_d;     // fluid-frame displacement magnitude, <= Dt'_rem
  double r_tilde; // r_d sqrt(3 kappa_s'/(4 Dt'_rem)), <= r~_max
  double f_free;  // r_d / Dt'_rem, in [0, 1]
  bool atom;      // the no-scatter atom was taken (P >= 1 - p_ns)
};

// The [MCNX-TRP-08] sampler: one uniform draw P in [0, 1) gives the
// displacement over the fluid-frame remainder dt_rem_p at scattering opacity
// kappa_s_p.
//
// The test is "continuous only if P < 1 - p_ns", so a = 0 (1 - p_ns = 0) and
// a NaN draw both land on the atom. The atom returns dt_rem_p itself and the
// literal f_free = 1 — no division and no pass through r~ or F — because
// [MCNX-TRP-10] pins its behaviour on f_free = 1. Once 1 - p_ns rounds to 1
// (a above about 37) no P in [0, 1) reaches the atom, as it must be: its mass
// is then below the spacing of the draws. On the continuous branch
// f_free = min(1, r~/r~_max) and r_d = f_free dt_rem_p, so r_d <= Dt'_rem
// holds in floating point; a draw just below the threshold may return
// f_free == 1 through that clamp, and `atom` is what tells the two apart.
MCNUX_HOST_DEVICE inline DiffusionDisplacement
diffusion_displacement(double P, double kappa_s_p, double dt_rem_p) noexcept {
  const double a = kappa_s_p * dt_rem_p;
  const double x_max = diffusion_rtilde_max(a);
  DiffusionDisplacement d{};
  if (P < diffusion_scatter_mass(a)) {
    const double x = diffusion_invert(P, a);
    const double f = x / x_max;
    d.r_tilde = x;
    d.f_free = f < 1.0 ? f : 1.0;
    d.r_d = d.f_free * dt_rem_p;
    d.atom = false;
    return d;
  }
  d.r_d = dt_rem_p;
  d.r_tilde = x_max;
  d.f_free = 1.0;
  d.atom = true;
  return d;
}

// ---------------------------------------------------------------------------
// Correlated momentum model  [MCNX-TRP-10]
// ---------------------------------------------------------------------------

// B(f_free): linear interpolation in f_free through the 21 tabulated values
// B_i = B(0.05 i), i = 0..20 (spec :294-301). f_free is clamped to [0, 1]; the
// comparisons are written so that a NaN lands on f_free = 0 and is never
// converted to an integer.
//
// The interpolant is the two-weight form (1 - t) B_i + t B_{i+1}, which
// returns the table value bitwise at t = 0 and at t = 1 (t = 1 occurs at
// f_free = 1, through the index cap); the difference form a + t (b - a) does
// not. A node input formed as i/20.0 gives 20 f == i exactly, so the nodes
// are reproduced bitwise (static_asserted below).
constexpr double diffusion_B(double f_free) noexcept {
  constexpr double table[21] = {1000.0, 18.74, 7.52, 4.75,  3.51,   2.78,
                                2.32,   2.00,  1.77, 1.60,  1.47,   1.36,
                                1.28,   1.21,  1.15, 1.10,  1.07,   1.04,
                                1.019,  1.0027, 1.0000001};
  const double lower = f_free > 0.0 ? f_free : 0.0; // NaN -> 0
  const double f = lower < 1.0 ? lower : 1.0;
  const double s = 20.0 * f; // in [0, 20]
  const int floor_s = int(s); // s >= 0: truncation is the floor
  const int i = floor_s < 19 ? floor_s : 19;
  const double t = s - double(i);
  return (1.0 - t) * table[i] + t * table[i + 1];
}

// cos(theta2) = B - (1 + B) ((B - 1)/(B + 1))^r for B > 1 and r in [0, 1), in
// the spec's power form (:288), clamped to [-1, 1]: rounding can leave the
// interval by an ulp (at r = 0 for a non-integer B, and as r -> 1), and the
// direction below takes the square root of 1 - cos^2.
//
// At large B the two terms are of size B and cancel to O(1), so the result
// carries an absolute error of order B eps (about 1e-13 at B_0 = 1000).
MCNUX_HOST_DEVICE inline double diffusion_cos_theta2(double B,
                                                     double r) noexcept {
  const double c = B - (1.0 + B) * std::pow((B - 1.0) / (B + 1.0), r);
  return c < -1.0 ? -1.0 : (c > 1.0 ? 1.0 : c);
}

// One sampled outgoing direction.
struct DiffusionMomentum {
  UnitVector3 n_out; // outgoing fluid-frame unit direction
  double cos_theta2; // n_out . n_f
};

// The [MCNX-TRP-10] direction: the outgoing fluid-frame unit direction at
// polar angle theta2 and azimuth phi2 = 2 pi u_phi about the free-streaming
// direction n_f (a unit vector), from the two uniform draws r and u_phi in
// [0, 1) and the f_free and `atom` flag of diffusion_displacement().
//
// The atom is pinned by rule and is keyed on the `atom` flag alone, never on
// f_free == 1 (the continuous branch can return f_free == 1 through its
// clamp; that case samples the table endpoint B_20 like any other f_free).
// On the atom the result is n_f itself, component for component, and the
// literal cos(theta2) = 1: no basis, no trigonometry, and f_free, r and
// u_phi are not read (consuming the two draws is the caller's bookkeeping,
// [MCNX-TRP-07]).
//
// Off the atom the direction is built on the azimuth basis documented at the
// top of this file.
MCNUX_HOST_DEVICE inline DiffusionMomentum
diffusion_momentum_direction(const UnitVector3 &n_f, double f_free, bool atom,
                             double r, double u_phi) noexcept {
  DiffusionMomentum m{};
  if (atom) {
    m.n_out = n_f;
    m.cos_theta2 = 1.0;
    return m;
  }

  const double c = diffusion_cos_theta2(diffusion_B(f_free), r);
  const double s = std::sqrt((1.0 - c) * (1.0 + c));
  const double phi = 2.0 * detail::pi * u_phi;
  const double cp = std::cos(phi);
  const double sp = std::sin(phi);

  const double sigma = n_f.z < 0.0 ? -1.0 : 1.0;
  const double a = -1.0 / (sigma + n_f.z);
  const double b = n_f.x * n_f.y * a;
  const double e1x = 1.0 + sigma * n_f.x * n_f.x * a;
  const double e1y = sigma * b;
  const double e1z = -sigma * n_f.x;
  const double e2x = b;
  const double e2y = sigma + n_f.y * n_f.y * a;
  const double e2z = -n_f.y;

  m.n_out.x = s * (cp * e1x + sp * e2x) + c * n_f.x;
  m.n_out.y = s * (cp * e1y + sp * e2y) + c * n_f.y;
  m.n_out.z = s * (cp * e1z + sp * e2z) + c * n_f.z;
  m.cos_theta2 = c;
  return m;
}

// The outgoing momentum of one diffusion episode and its exchange.
struct DiffusionExchange {
  CoordinateMomentum p_out; // p^t and the lower p_i the packet is left with
  double cos_theta2;        // n_out . n_f of the direction law
  LedgerDelta delta;        // N (p_out - p_in), dL = 0: one scattering
};

// The [MCNX-TRP-10] outgoing momentum and exchange of one packet (see
// OUTGOING MOMENTUM AND EXCHANGE at the top of this file).
//
//   tet, gm         the pinned tetrad of the scattering cell and the
//                   spacetime metric it was built on
//   nu              the fluid-frame energy (unchanged by the episode)
//   n_f             the free-streaming direction (the n_f the legs return)
//   f_free, atom    of diffusion_displacement(); the atom is keyed on the
//                   flag alone
//   r, u_phi        the raw draws k = 3, 4 of [MCNX-TRP-07]
//   N               the packet weight
//   pt_in, p_in     the incoming p^t and lower p_i (see READING TAKEN)
//
// Nothing is drawn and nothing is written through an argument.
MCNUX_HOST_DEVICE inline DiffusionExchange
diffusion_momentum_exchange(const Tetrad &tet, const SpacetimeMetric &gm,
                            double nu, const UnitVector3 &n_f, double f_free,
                            bool atom, double r, double u_phi, double N,
                            double pt_in, const double p_in[3]) noexcept {
  const DiffusionMomentum m =
      diffusion_momentum_direction(n_f, f_free, atom, r, u_phi);
  DiffusionExchange x{};
  x.p_out = transform_to_coordinate_frame(tet, gm, nu, m.n_out);
  x.cos_theta2 = m.cos_theta2;
  x.delta = scattering_delta(N, pt_in, p_in[0], p_in[1], p_in[2], x.p_out.pt,
                             x.p_out.px, x.p_out.py, x.p_out.pz);
  return x;
}

// ---------------------------------------------------------------------------
// Compile-time checks. The displacement law is checked at runtime (rows
// 204..215), the momentum law beyond its table at runtime (rows 216..226),
// the outgoing momentum and exchange at runtime (rows 235..239).
// ---------------------------------------------------------------------------

static_assert(std::is_trivially_copyable<DiffusionDisplacement>::value,
              "[MCNX-TRP-08] DiffusionDisplacement must be trivially copyable "
              "(returned from and stored by device kernels)");

// The branch uses no second draw: the sampler takes exactly one draw and the
// two physical inputs, and this header includes no generator.
static_assert(
    std::is_same<decltype(&diffusion_displacement),
                 DiffusionDisplacement (*)(double, double,
                                           double) noexcept>::value,
    "[MCNX-TRP-08] the displacement sampler takes the single draw P, "
    "kappa_s' and Dt'_rem, and nothing else");

static_assert(std::is_trivially_copyable<DiffusionMomentum>::value,
              "[MCNX-TRP-10] DiffusionMomentum must be trivially copyable "
              "(returned from and stored by device kernels)");

// Two draws and nothing else random: the axis, f_free, the atom flag, r and
// u_phi. No overloads.
static_assert(
    std::is_same<decltype(&diffusion_momentum_direction),
                 DiffusionMomentum (*)(const UnitVector3 &, double, bool,
                                       double, double) noexcept>::value,
    "[MCNX-TRP-10] the momentum direction takes n_f, f_free, the atom flag "
    "and the two draws r and u_phi, and nothing else");

static_assert(std::is_trivially_copyable<DiffusionExchange>::value,
              "[MCNX-TRP-10] DiffusionExchange must be trivially copyable "
              "(returned from and stored by device kernels)");

// No generator, no species, and nothing writable: the pinned tetrad and
// metric, nu, the axis, f_free, the atom flag, the two draws, the weight and
// the incoming momentum, all by value or by const reference. No overloads.
static_assert(
    std::is_same<decltype(&diffusion_momentum_exchange),
                 DiffusionExchange (*)(const Tetrad &, const SpacetimeMetric &,
                                       double, const UnitVector3 &, double,
                                       bool, double, double, double, double,
                                       const double *) noexcept>::value,
    "[MCNX-TRP-10] the outgoing-momentum operator takes the pinned tetrad "
    "and metric, nu, n_f, f_free, the atom flag, the draws r and u_phi, the "
    "weight and the incoming (p^t, p_i), all read-only, and nothing else");

// The 21 tabulated values B_i = B(0.05 i), exactly, at nodes formed as i/20.
static_assert(diffusion_B(0 / 20.0) == 1000.0 &&
                  diffusion_B(1 / 20.0) == 18.74 &&
                  diffusion_B(2 / 20.0) == 7.52 &&
                  diffusion_B(3 / 20.0) == 4.75 &&
                  diffusion_B(4 / 20.0) == 3.51 &&
                  diffusion_B(5 / 20.0) == 2.78 &&
                  diffusion_B(6 / 20.0) == 2.32 &&
                  diffusion_B(7 / 20.0) == 2.00 &&
                  diffusion_B(8 / 20.0) == 1.77 &&
                  diffusion_B(9 / 20.0) == 1.60 &&
                  diffusion_B(10 / 20.0) == 1.47,
              "[MCNX-TRP-10] B(0.05 i) must equal the tabulated B_i exactly "
              "(i = 0..10)");
static_assert(diffusion_B(11 / 20.0) == 1.36 &&
                  diffusion_B(12 / 20.0) == 1.28 &&
                  diffusion_B(13 / 20.0) == 1.21 &&
                  diffusion_B(14 / 20.0) == 1.15 &&
                  diffusion_B(15 / 20.0) == 1.10 &&
                  diffusion_B(16 / 20.0) == 1.07 &&
                  diffusion_B(17 / 20.0) == 1.04 &&
                  diffusion_B(18 / 20.0) == 1.019 &&
                  diffusion_B(19 / 20.0) == 1.0027 &&
                  diffusion_B(20 / 20.0) == 1.0000001,
              "[MCNX-TRP-10] B(0.05 i) must equal the tabulated B_i exactly "
              "(i = 11..20)");

// f_free outside [0, 1] is clamped to the end nodes.
static_assert(diffusion_B(-0.5) == 1000.0 && diffusion_B(-1e300) == 1000.0 &&
                  diffusion_B(1.5) == 1.0000001 &&
                  diffusion_B(1e300) == 1.0000001,
              "[MCNX-TRP-10] B clamps f_free to [0, 1]");

} // namespace MCNuX

#endif // MCNUX_DIFFUSION_HXX
