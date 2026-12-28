// ---------------------------------------------------------------------------
// Rows 204..215 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the two-branch diffusion displacement law of
// specs/trapped-regime-treatment.md [MCNX-TRP-08] through mcnux_diffusion.hxx.
//
// The law's functions are not constexpr (erf, erfc, exp, expm1, sqrt), so all
// of its checks are here. Every row is boolean or bitwise, so the golden data
// holds only 0/1 and does not depend on the math library. The reference forms
// of F and G below are retyped from the spec and share nothing with the
// header but the standard library.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_diffusion.hxx"
#include "mcnux_tetrad.hxx"
#include "mcnux_units.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace MCNuX {

namespace {

// The spec's absolute bound on the inverted r~, and the bound of the other
// closed-form rows.
constexpr double tol_rtilde = 1e-12;
constexpr double tol_closed = 1e-14;

// 2^-53: the smallest positive draw of a 53-bit generator, and 1 minus the
// largest one.
constexpr double two_m53 = 1.0 / 9007199254740992.0;

bool same_bits(double a, double b) noexcept {
  std::uint64_t ua, ub;
  std::memcpy(&ua, &a, sizeof ua);
  std::memcpy(&ub, &b, sizeof ub);
  return ua == ub;
}

// F(x) = erf(x) - (2/sqrt(pi)) x exp(-x^2), retyped.
double ref_F_closed(double x) {
  return std::erf(x) - 2.0 / std::sqrt(detail::pi) * x * std::exp(-x * x);
}

// G(x) = 1 - F(x) = erfc(x) + (2/sqrt(pi)) x exp(-x^2), retyped.
double ref_G(double x) {
  return std::erfc(x) + 2.0 / std::sqrt(detail::pi) * x * std::exp(-x * x);
}

// The reference F of the inversion rows: the retyped closed form where it
// resolves 1e-12 in the argument, the header's series below that (rows 205
// and 206 are what certify the series).
double ref_F(double x) {
  return x >= 0.03125 ? ref_F_closed(x) : diffusion_F(x);
}

// One sampler input.
struct DiffusionCase {
  double P, kappa, dt;
};

static_assert(std::is_trivially_copyable<DiffusionCase>::value,
              "cases are copied to the device");

// Non-power-of-two remainder of the pinned sweep.
constexpr double sweep_dt = 0.7;

// kappa_s' Dt'_rem of the pinned sweep: a pure-series case (r~_max << 1), the
// bulk, and r~_max beyond the tail bracket.
constexpr double sweep_a[] = {1e-6, 0.1, 1.0, 3.0, 10.0, 30.0, 100.0, 1e4};

// P as fractions of 1 - p_ns.
constexpr double sweep_frac[] = {1e-12, 1e-6, 1e-3, 0.1,      0.25,     0.5,
                                 0.75,  0.9,  0.99, 1 - 1e-6, 1 - 1e-12};

// The continuous-branch sweep: per a, P = 0, the smallest positive draw, the
// fractions above, and the double just below the threshold.
std::vector<DiffusionCase> continuous_sweep() {
  std::vector<DiffusionCase> cases;
  for (const double a_nominal : sweep_a) {
    const double kappa = a_nominal / sweep_dt;
    const double q = diffusion_scatter_mass(kappa * sweep_dt);
    cases.push_back({0.0, kappa, sweep_dt});
    if (two_m53 < q)
      cases.push_back({two_m53, kappa, sweep_dt});
    for (const double f : sweep_frac)
      if (f * q < q)
        cases.push_back({f * q, kappa, sweep_dt});
    cases.push_back({std::nextafter(q, 0.0), kappa, sweep_dt});
  }
  return cases;
}

// The no-scatter atom: P at the threshold, between it and 1, and the largest
// draw; and a = 0 (through kappa_s' = 0 and through Dt'_rem = 0) with every
// P, including 0.
std::vector<DiffusionCase> atom_cases() {
  const double kappa = 0.3, dt = 1.7;
  const double q = diffusion_scatter_mass(kappa * dt);
  return {{q, kappa, dt},          {0.5 * (q + 1.0), kappa, dt},
          {1.0 - two_m53, kappa, dt}, {0.0, 0.0, dt},
          {0.25, 0.0, dt},         {1.0 - two_m53, 0.0, dt},
          {0.0, kappa, 0.0},       {0.625, kappa, 0.0}};
}

// The sampler over the cases, in the execution space of the packet kernels.
std::vector<DiffusionDisplacement>
device_samples(const std::vector<DiffusionCase> &cases) {
  const int count = int(cases.size());
  amrex::Gpu::DeviceVector<DiffusionCase> cases_dev(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                   cases_dev.begin());
  amrex::Gpu::DeviceVector<DiffusionDisplacement> staging(count);

  const DiffusionCase *const in = cases_dev.data();
  DiffusionDisplacement *const out = staging.data();
  amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE(int i) noexcept {
    out[i] = diffusion_displacement(in[i].P, in[i].kappa, in[i].dt);
  });
  amrex::Gpu::streamSynchronize(); // before cases_dev and staging go away

  std::vector<DiffusionDisplacement> got(count);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());
  return got;
}

} // namespace

void append_diffusion_rows(Battery &b) {
  // Row 204 — F(0) = 0 exactly.
  b.add_exact("diffusion.F.zero", diffusion_F(0.0), 0.0);

  // Row 205 — F against the closed form at pinned x on both sides of the
  // series switch, to 1e-14 absolute.
  {
    bool ok = true;
    for (const double x : {0.25, 0.375, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0})
      ok = ok && std::fabs(diffusion_F(x) - ref_F_closed(x)) <= tol_closed;
    b.add_boolean("diffusion.F.closed_form", ok);
  }

  // Row 206 — where the closed form has cancelled away,
  // F = (4/(3 sqrt(pi))) x^3 (1 - 3x^2/5 + 3x^4/14 - ...).
  {
    bool ok = true;
    for (const double x : {1.0 / 1024.0, 1.0 / 1048576.0}) {
      const double x2 = x * x;
      const double want = 4.0 / (3.0 * std::sqrt(detail::pi)) * x * x2 *
                          (1.0 - 3.0 * x2 / 5.0 + 3.0 * x2 * x2 / 14.0);
      ok = ok && detail::approx_eq(diffusion_F(x), want, detail::rtol_machine);
    }
    b.add_boolean("diffusion.F.small_x_series", ok);
  }

  // Row 207 — F is nondecreasing and stays in [0, 1] over a pinned grid: 0,
  // geometric up to the series region, points straddling the switch, uniform
  // out to 8.
  {
    std::vector<double> grid{0.0};
    for (int e = -40; e <= -2; ++e)
      grid.push_back(std::ldexp(1.0, e));
    for (const double x : {0.3, 0.4, 0.49, 0.4999, 0.5, 0.5001, 0.51, 0.6})
      grid.push_back(x);
    for (int i = 3; i <= 32; ++i)
      grid.push_back(0.25 * i);
    bool ok = diffusion_F(grid.front()) >= 0.0 &&
              diffusion_F(grid.back()) <= 1.0;
    for (std::size_t i = 1; i < grid.size(); ++i)
      ok = ok && grid[i - 1] < grid[i] &&
           diffusion_F(grid[i - 1]) <= diffusion_F(grid[i]);
    b.add_boolean("diffusion.F.nondecreasing", ok);
  }

  // Row 208 — G is the complement of F, and keeps its relative accuracy in
  // the tail where 1 - F does not.
  {
    bool ok = true;
    for (const double x : {0.25, 0.5, 1.0, 1.5, 2.0, 3.0})
      ok = ok && std::fabs(diffusion_F(x) + diffusion_G(x) - 1.0) <= tol_closed;
    for (const double x : {1.0, 2.0, 4.0, 6.0, 8.0})
      ok = ok && detail::approx_eq(diffusion_G(x), ref_G(x),
                                   detail::rtol_machine);
    b.add_boolean("diffusion.G.complement", ok);
  }

  const std::vector<DiffusionCase> atoms = atom_cases();
  const std::vector<DiffusionCase> sweep = continuous_sweep();

  // Row 209 — P >= 1 - p_ns gives r_d = Dt'_rem and f_free = 1 exactly, with
  // r~ = r~_max.
  {
    bool ok = true;
    for (const DiffusionCase &c : atoms) {
      const DiffusionDisplacement d = diffusion_displacement(c.P, c.kappa, c.dt);
      ok = ok && d.atom && same_bits(d.r_d, c.dt) &&
           same_bits(d.f_free, 1.0) &&
           same_bits(d.r_tilde, diffusion_rtilde_max(c.kappa * c.dt));
    }
    b.add_boolean("diffusion.atom.exact", ok);
  }

  // Row 210 — the branch is the comparison P < 1 - p_ns on the one draw: the
  // threshold itself takes the atom and the double below it does not; and
  // once 1 - p_ns rounds to 1 the largest draw is continuous.
  {
    bool ok = true;
    for (const double a_nominal : {1e-6, 0.1, 1.0, 3.0, 10.0, 30.0}) {
      const double kappa = a_nominal / sweep_dt;
      const double q = diffusion_scatter_mass(kappa * sweep_dt);
      ok = ok && q > 0.0 && q < 1.0 &&
           diffusion_displacement(q, kappa, sweep_dt).atom &&
           !diffusion_displacement(std::nextafter(q, 0.0), kappa, sweep_dt)
                .atom;
    }
    for (const double a_nominal : {40.0, 100.0, 1e4}) {
      const double kappa = a_nominal / sweep_dt;
      ok = ok && diffusion_scatter_mass(kappa * sweep_dt) == 1.0 &&
           !diffusion_displacement(1.0 - two_m53, kappa, sweep_dt).atom;
    }
    b.add_boolean("diffusion.branch.threshold", ok);
  }

  // Rows 211..214 over the continuous sweep.
  //
  // The 1e-12 bound on r~ is certified by bracketing the target between the
  // kernel at r~ -+ 1e-12, in the space where the target is well conditioned:
  // F(r~) = T for T <= 1/2 (row 211), G(r~) = C = 1 - T beyond (row 212; an
  // F-space check cannot resolve 1e-12 past r~ of about 3.5). T and C are
  // retyped here, C in its cancellation-free form.
  bool bulk_ok = true, tail_ok = true, cap_ok = true, trip_ok = true;
  int n_bulk = 0, n_tail = 0, n_trip = 0;
  bool tiny_root = false, series_only = false, far_root = false,
       beyond_bracket = false;
  for (const DiffusionCase &c : sweep) {
    const double a = c.kappa * c.dt;
    const double q = diffusion_scatter_mass(a);
    const double x_max = std::sqrt(0.75 * a);
    const DiffusionDisplacement d = diffusion_displacement(c.P, c.kappa, c.dt);
    const double x = d.r_tilde;

    const double T = c.P * ref_F(x_max) / q;
    if (d.atom) {
      bulk_ok = tail_ok = false;
    } else if (c.P == 0.0) {
      ++n_bulk;
      bulk_ok = bulk_ok && same_bits(x, 0.0) && same_bits(d.r_d, 0.0);
    } else if (T <= 0.5) {
      ++n_bulk;
      const double below = x > tol_rtilde ? x - tol_rtilde : 0.0;
      bulk_ok = bulk_ok && ref_F(below) <= T && T <= ref_F(x + tol_rtilde);
      tiny_root = tiny_root || (x > 0.0 && x < 1e-4);
      series_only = series_only || x_max < 1e-2;
    } else {
      ++n_tail;
      const double excess = (1.0 - c.P) - std::exp(-a);
      const double C = ((excess > 0.0 ? excess : 0.0) + c.P * ref_G(x_max)) / q;
      tail_ok = tail_ok && ref_G(x + tol_rtilde) <= C &&
                C <= ref_G(x - tol_rtilde);
      far_root = far_root || x > 4.0;
      beyond_bracket = beyond_bracket || x_max > 8.0;
    }

    // Row 213 — the causal cap.
    cap_ok = cap_ok && x >= 0.0 && x <= x_max && d.r_d >= 0.0 &&
             d.r_d <= c.dt && d.f_free >= 0.0 && d.f_free <= 1.0;

    // Row 214 — r~ = r_d sqrt(3 kappa_s'/(4 Dt'_rem)) and f_free =
    // r_d/Dt'_rem, on the points the cap does not clamp.
    if (!d.atom && x < x_max) {
      ++n_trip;
      trip_ok = trip_ok &&
                detail::approx_eq(d.r_d * std::sqrt(3.0 * c.kappa /
                                                    (4.0 * c.dt)),
                                  x, detail::rtol_machine) &&
                detail::approx_eq(d.r_d / c.dt, d.f_free,
                                  detail::rtol_machine);
    }
  }
  for (const DiffusionCase &c : atoms) {
    const DiffusionDisplacement d = diffusion_displacement(c.P, c.kappa, c.dt);
    cap_ok = cap_ok && d.r_tilde <= diffusion_rtilde_max(c.kappa * c.dt) &&
             d.r_d <= c.dt && d.f_free <= 1.0;
  }

  // Row 211 — the bulk, including a root of order 1e-5 and a pure-series
  // case; P = 0 gives r~ = 0 exactly.
  b.add_boolean("diffusion.invert.bulk",
                bulk_ok && n_bulk > 0 && tiny_root && series_only);
  // Row 212 — the tail, including a root beyond 4 and r~_max beyond the
  // bracket.
  b.add_boolean("diffusion.invert.tail",
                tail_ok && n_tail > 0 && far_root && beyond_bracket);
  // Row 213.
  b.add_boolean("diffusion.causal_cap", cap_ok);
  // Row 214.
  b.add_boolean("diffusion.rtilde_roundtrip", trip_ok && n_trip > 0);

  // Row 215 — the sampler in a device kernel agrees with the host: the same
  // branch everywhere, the atom bitwise, the continuous branch to the
  // inversion bound and inside the causal cap.
  {
    std::vector<DiffusionCase> cases = sweep;
    cases.insert(cases.end(), atoms.begin(), atoms.end());
    const std::vector<DiffusionDisplacement> dev = device_samples(cases);
    bool ok = dev.size() == cases.size();
    for (std::size_t i = 0; ok && i < cases.size(); ++i) {
      const DiffusionCase &c = cases[i];
      const DiffusionDisplacement h = diffusion_displacement(c.P, c.kappa, c.dt);
      const DiffusionDisplacement &g = dev[i];
      ok = g.atom == h.atom;
      if (h.atom)
        ok = ok && same_bits(g.r_d, h.r_d) && same_bits(g.f_free, h.f_free) &&
             same_bits(g.r_tilde, h.r_tilde);
      else
        ok = ok && std::fabs(g.r_tilde - h.r_tilde) <= tol_rtilde &&
             g.r_d >= 0.0 && g.r_d <= c.dt && g.f_free >= 0.0 &&
             g.f_free <= 1.0;
    }
    b.add_boolean("diffusion.device.host_agreement", ok);
  }
}

} // namespace MCNuX
