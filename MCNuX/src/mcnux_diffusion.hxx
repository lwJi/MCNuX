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
// Nothing here draws a random number: the one uniform draw P is passed in as
// a plain double (the mcnux_tetrad.hxx convention), and the branch is a
// comparison on it. Nothing in the episode loop calls these functions yet;
// the diffusion episode itself ([MCNX-TRP-06], [MCNX-TRP-07], [MCNX-TRP-09],
// [MCNX-TRP-10]) is later work.
//
// The functions are not constexpr (std::erf, std::erfc, std::exp, std::expm1,
// std::sqrt), so their checks are runtime rows 204..215 of the self-test
// battery (mcnux_selftest_diffusion.cxx); the static_asserts at the end pin
// only the layout and the one-draw signature.
//
// Deliberately free of cctk.h, AMReX, and CarpetX includes.
// ---------------------------------------------------------------------------

#ifndef MCNUX_DIFFUSION_HXX
#define MCNUX_DIFFUSION_HXX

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
// Compile-time checks. The law itself is checked at runtime (rows 204..215).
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

} // namespace MCNuX

#endif // MCNUX_DIFFUSION_HXX
