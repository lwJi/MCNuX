// ---------------------------------------------------------------------------
// Rows 204..239 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the diffusion laws of
// specs/trapped-regime-treatment.md through mcnux_diffusion.hxx: the
// two-branch displacement law [MCNX-TRP-08] (rows 204..215,
// append_diffusion_rows) and the correlated-momentum law [MCNX-TRP-10] (rows
// 216..226, append_diffusion_momentum_rows); the diffusion-episode draw
// map [MCNX-TRP-07] through diffusion_uniforms of mcnux_interactions.hxx (row
// 227, append_diffusion_uniforms_rows); and the two-leg position update
// [MCNX-TRP-09] through diffusion_legs of mcnux_diffusion_legs.hxx (rows
// 228..234, append_diffusion_legs_rows; host-side, on synthetic in-memory
// vertex data); and the outgoing momentum and exchange of the episode
// [MCNX-TRP-10] through diffusion_momentum_exchange of mcnux_diffusion.hxx
// (rows 235..239, append_diffusion_exchange_rows; on the legs rows' flat and
// curved fixtures).
//
// The laws' functions are not constexpr (erf, erfc, exp, expm1, sqrt, pow,
// sin, cos), so their checks are here. Every row is boolean or bitwise, so
// the golden data holds only 0/1 and does not depend on the math library.
// The reference forms (F, G, the B table, the polar-angle law) are retyped
// from the spec and share nothing with the header but the standard library.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_diffusion.hxx"
#include "mcnux_diffusion_legs.hxx"
#include "mcnux_fluid.hxx"
#include "mcnux_geodesic.hxx"
#include "mcnux_interactions.hxx"
#include "mcnux_rng.hxx"
#include "mcnux_srcterms.hxx"
#include "mcnux_tetrad.hxx"
#include "mcnux_units.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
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

// ---------------------------------------------------------------------------
// Rows 216..226 — the correlated-momentum law [MCNX-TRP-10]
// ---------------------------------------------------------------------------

namespace {

// The 21 tabulated values B_i = B(0.05 i), retyped from the spec (:298-300).
constexpr double ref_B_table[21] = {1000,  18.74,  7.52, 4.75, 3.51, 2.78,
                                    2.32,  2.00,   1.77, 1.60, 1.47, 1.36,
                                    1.28,  1.21,   1.15, 1.10, 1.07, 1.04,
                                    1.019, 1.0027, 1.0000001};

// cos theta2 = B - (1 + B) ((B - 1)/(B + 1))^r, retyped (:288).
double ref_cos_theta2(double B, double r) {
  return B - (1 + B) * std::pow((B - 1) / (B + 1), r);
}

// One direction input.
struct MomentumCase {
  UnitVector3 n_f;
  double f_free;
  bool atom;
  double r, u_phi;
};

static_assert(std::is_trivially_copyable<MomentumCase>::value,
              "cases are copied to the device");

// The polar axes: the six axis directions (the -z pole is where a
// single-chart basis would be singular), and generic directions of the
// isotropic draw, including its u1 = 0 pole and near-pole points.
std::vector<UnitVector3> momentum_axes() {
  std::vector<UnitVector3> axes{{1.0, 0.0, 0.0},  {-1.0, 0.0, 0.0},
                                {0.0, 1.0, 0.0},  {0.0, -1.0, 0.0},
                                {0.0, 0.0, 1.0},  {0.0, 0.0, -1.0}};
  const double u1s[] = {0.0, 1e-12, 0.03, 0.31, 0.5, 0.77, 1.0 - 1e-12,
                        1.0 - two_m53};
  const double u2s[] = {0.0, 0.11, 0.37, 0.64, 0.93};
  for (const double u1 : u1s)
    for (const double u2 : u2s)
      axes.push_back(fluid_frame_direction(u1, u2));
  return axes;
}

constexpr double momentum_f[] = {0.0,  0.01, 0.05, 0.125, 0.35, 0.5,
                                 0.62, 0.8,  0.95, 0.999, 1.0};
constexpr double momentum_r[] = {0.0, two_m53,  1e-3, 0.25,
                                 0.5, 0.875,    0.999, 1.0 - two_m53};
constexpr double momentum_u_phi[] = {0.0, 0.125, 0.25,         0.4,
                                     0.5, 0.71,  0.75, 1.0 - two_m53};

// The non-atom grid: every axis with every (f_free, r, u_phi), f_free = 1
// (without the atom flag) included.
std::vector<MomentumCase> momentum_grid() {
  std::vector<MomentumCase> cases;
  for (const UnitVector3 &n : momentum_axes())
    for (const double f : momentum_f)
      for (const double r : momentum_r)
        for (const double u : momentum_u_phi)
          cases.push_back({n, f, false, r, u});
  return cases;
}

// The atom: f_free = 1 with the flag set, for every r (r = 0 included) and
// several azimuth draws, over every axis.
std::vector<MomentumCase> momentum_atom_cases() {
  std::vector<MomentumCase> cases;
  for (const UnitVector3 &n : momentum_axes())
    for (const double r : {0.0, two_m53, 0.5, 1.0 - two_m53})
      for (const double u : {0.0, 0.25, 0.6, 1.0 - two_m53})
        cases.push_back({n, 1.0, true, r, u});
  return cases;
}

DiffusionMomentum momentum_of(const MomentumCase &c) {
  return diffusion_momentum_direction(c.n_f, c.f_free, c.atom, c.r, c.u_phi);
}

bool same_vector_bits(const UnitVector3 &a, const UnitVector3 &b) noexcept {
  return same_bits(a.x, b.x) && same_bits(a.y, b.y) && same_bits(a.z, b.z);
}

// The direction over the cases, in the execution space of the packet kernels.
std::vector<DiffusionMomentum>
device_momenta(const std::vector<MomentumCase> &cases) {
  const int count = int(cases.size());
  amrex::Gpu::DeviceVector<MomentumCase> cases_dev(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                   cases_dev.begin());
  amrex::Gpu::DeviceVector<DiffusionMomentum> staging(count);

  const MomentumCase *const in = cases_dev.data();
  DiffusionMomentum *const out = staging.data();
  amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE(int i) noexcept {
    out[i] = diffusion_momentum_direction(in[i].n_f, in[i].f_free, in[i].atom,
                                          in[i].r, in[i].u_phi);
  });
  amrex::Gpu::streamSynchronize(); // before cases_dev and staging go away

  std::vector<DiffusionMomentum> got(count);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());
  return got;
}

} // namespace

void append_diffusion_momentum_rows(Battery &b) {
  // Row 216 — B(0.05 i) is the tabulated B_i, bitwise, for all 21 nodes
  // (nodes formed as i/20, for which 20 f == i exactly).
  {
    bool ok = true;
    for (int i = 0; i <= 20; ++i)
      ok = ok && same_bits(diffusion_B(i / 20.0), ref_B_table[i]);
    b.add_boolean("diffusion.B.nodes", ok);
  }

  // Row 217 — between nodes B is the linear interpolant, to 1e-14 relative:
  // literal expectations at midpoints and off-midpoint points, and the
  // retyped interpolant over every interval.
  {
    bool ok = true;
    const double pinned[][2] = {
        {0.025, 509.37},     // (1000 + 18.74)/2
        {0.01, 803.748},     // 0.8 1000 + 0.2 18.74
        {0.06, 16.496},      // 0.8 18.74 + 0.2 7.52
        {0.125, 6.135},      // (7.52 + 4.75)/2
        {0.37, 1.908},       // 0.6 2.00 + 0.4 1.77
        {0.83, 1.052},       // 0.4 1.07 + 0.6 1.04
        {0.975, 1.00135005}, // (1.0027 + 1.0000001)/2
    };
    for (const auto &p : pinned)
      ok = ok && detail::approx_eq(diffusion_B(p[0]), p[1],
                                   detail::rtol_machine);
    for (int i = 0; i < 20; ++i)
      for (const double t : {0.125, 0.3, 0.5, 0.7, 0.875}) {
        const double f = (i + t) / 20.0;
        const double want =
            ref_B_table[i] + t * (ref_B_table[i + 1] - ref_B_table[i]);
        ok = ok && detail::approx_eq(diffusion_B(f), want,
                                     detail::rtol_machine);
      }
    b.add_boolean("diffusion.B.interpolation", ok);
  }

  // Row 218 — f_free outside [0, 1] gives the end nodes; B > 1 everywhere and
  // non-increasing in f_free over a fine sweep.
  {
    bool ok = same_bits(diffusion_B(-1e-300), 1000.0) &&
              same_bits(diffusion_B(-0.25), 1000.0) &&
              same_bits(diffusion_B(-1e300), 1000.0) &&
              same_bits(diffusion_B(std::nextafter(1.0, 2.0)), 1.0000001) &&
              same_bits(diffusion_B(1.25), 1.0000001) &&
              same_bits(diffusion_B(1e300), 1.0000001);
    double prev = diffusion_B(0.0);
    for (int k = 1; k <= 4000; ++k) {
      const double now = diffusion_B(k / 4000.0);
      ok = ok && now > 1.0 && now <= prev;
      prev = now;
    }
    b.add_boolean("diffusion.B.clamp_monotone", ok);
  }

  // Row 219 — cos theta2 against the retyped law at pinned (f_free, r), to
  // 1e-14 absolute, with B retyped per point; and against closed forms that
  // do not go through pow. The pinned points have f_free >= 0.05 (B <= 18.74):
  // the law subtracts two numbers of size B, so its absolute error is of
  // order B eps, which at B_0 = 1000 is about 1e-13 — that corner is bounded
  // separately, by 1e-14 (1 + B).
  {
    bool ok = true;
    const double pinned[][3] = {
        // f_free, r, B(f_free)
        {0.05, 0.25, 18.74},  {0.1, 0.6, 7.52},     {0.125, 0.3, 6.135},
        {0.2, 0.0, 3.51},     {0.35, 0.5, 2.00},    {0.45, 0.5, 1.60},
        {0.5, 0.75, 1.47},    {0.75, 0.125, 1.10},  {0.9, 0.4, 1.019},
        {0.95, 0.9, 1.0027},  {0.83, 0.55, 1.052},  {0.35, 1.0 - two_m53, 2.00},
    };
    for (const auto &p : pinned) {
      const double got = diffusion_cos_theta2(diffusion_B(p[0]), p[1]);
      ok = ok && std::fabs(got - ref_cos_theta2(p[2], p[1])) <= tol_closed &&
           got >= -1.0 && got <= 1.0;
    }
    // B = 2, r = 1/2: 2 - 3 sqrt(1/3) = 2 - sqrt(3).
    ok = ok && std::fabs(diffusion_cos_theta2(diffusion_B(0.35), 0.5) -
                         (2.0 - std::sqrt(3.0))) <= tol_closed;
    // B = 1.6, r = 1/2: 1.6 - 2.6 sqrt(3/13).
    ok = ok && std::fabs(diffusion_cos_theta2(diffusion_B(0.45), 0.5) -
                         (1.6 - 2.6 * std::sqrt(3.0 / 13.0))) <= tol_closed;
    // B = 7.52, r = 1/2: 7.52 - 8.52 sqrt(6.52/8.52).
    ok = ok && std::fabs(diffusion_cos_theta2(diffusion_B(0.1), 0.5) -
                         (7.52 - 8.52 * std::sqrt(6.52 / 8.52))) <= tol_closed;
    // r = 0: B - (1 + B) = -1, the backward end of the law.
    for (const double f : {0.05, 0.2, 0.35, 0.5, 0.75, 0.95})
      ok = ok &&
           std::fabs(diffusion_cos_theta2(diffusion_B(f), 0.0) + 1.0) <=
               tol_closed;
    // The large-B corner, with the bound scaled by the cancellation.
    for (const double r : {0.0, 0.25, 0.5, 0.75})
      ok = ok && std::fabs(diffusion_cos_theta2(diffusion_B(0.0), r) -
                           ref_cos_theta2(1000, r)) <=
                     tol_closed * (1.0 + 1000.0);
    b.add_boolean("diffusion.cos_theta2.law", ok);
  }

  // Row 220 — cos theta2 is finite and in [-1, 1] over an (f_free, r) grid:
  // f_free = 0 and f_free = 1 (the table endpoint, not the atom), r = 0 and
  // the largest draw included.
  {
    bool ok = true;
    int n = 0;
    for (int k = 0; k <= 200; ++k) {
      const double B = diffusion_B(k / 200.0);
      for (const double r :
           {0.0, two_m53, 1e-9, 1e-3, 0.1, 0.25, 0.5, 0.75, 0.9, 0.999,
            1.0 - 1e-9, 1.0 - two_m53}) {
        const double c = diffusion_cos_theta2(B, r);
        ok = ok && std::isfinite(c) && c >= -1.0 && c <= 1.0;
        ++n;
      }
    }
    b.add_boolean("diffusion.cos_theta2.range", ok && n > 0);
  }

  const std::vector<MomentumCase> atoms = momentum_atom_cases();
  const std::vector<MomentumCase> grid = momentum_grid();

  // Row 221 — the atom pin: cos theta2 is 1 and the outgoing direction is
  // n_f, bitwise, for every r (r = 0 included) and every azimuth draw.
  {
    bool ok = !atoms.empty();
    bool saw_r0 = false, saw_minus_z = false;
    for (const MomentumCase &c : atoms) {
      const DiffusionMomentum m = momentum_of(c);
      ok = ok && same_bits(m.cos_theta2, 1.0) &&
           same_vector_bits(m.n_out, c.n_f);
      saw_r0 = saw_r0 || c.r == 0.0;
      saw_minus_z = saw_minus_z || c.n_f.z == -1.0;
    }
    b.add_boolean("diffusion.momentum.atom_exact",
                  ok && saw_r0 && saw_minus_z);
  }

  // Rows 222..223 over the non-atom grid.
  {
    bool norm_ok = !grid.empty(), polar_ok = !grid.empty();
    for (const MomentumCase &c : grid) {
      const DiffusionMomentum m = momentum_of(c);
      const UnitVector3 &o = m.n_out;
      // Row 222 — the outgoing direction is a unit vector.
      norm_ok = norm_ok &&
                detail::near_machine_abs(
                    std::sqrt(o.x * o.x + o.y * o.y + o.z * o.z), 1.0);
      // Row 223 — it sits at the returned polar angle about n_f, and that
      // cosine is in range.
      polar_ok = polar_ok &&
                 detail::near_machine_abs(
                     o.x * c.n_f.x + o.y * c.n_f.y + o.z * c.n_f.z,
                     m.cos_theta2) &&
                 m.cos_theta2 >= -1.0 && m.cos_theta2 <= 1.0;
    }
    b.add_boolean("diffusion.momentum.unit_norm", norm_ok);
    b.add_boolean("diffusion.momentum.polar_angle", polar_ok);
  }

  // Row 224 — the azimuth convention documented in mcnux_diffusion.hxx: phi2
  // runs from e1 towards e2, with (e1, e2) = (+x, +y) at n_f = +z and
  // (+x, -y) at n_f = -z; and at a generic axis the transverse part at
  // u_phi = 0 and 1/4 is e1 and e2 of the documented basis, retyped.
  {
    bool ok = true;
    const double f = 0.35, r = 0.5; // cos theta2 = 2 - sqrt(3)
    const double c = 2.0 - std::sqrt(3.0);
    const double s = std::sqrt(1.0 - c * c);
    const auto close = [](const UnitVector3 &got, double x, double y,
                          double z) {
      return detail::near_machine_abs(got.x, x) &&
             detail::near_machine_abs(got.y, y) &&
             detail::near_machine_abs(got.z, z);
    };
    const UnitVector3 up{0.0, 0.0, 1.0}, down{0.0, 0.0, -1.0};
    const auto dir = [&](const UnitVector3 &n, double u) {
      return diffusion_momentum_direction(n, f, false, r, u).n_out;
    };
    ok = ok && close(dir(up, 0.0), s, 0.0, c) &&
         close(dir(up, 0.25), 0.0, s, c) && close(dir(up, 0.5), -s, 0.0, c) &&
         close(dir(up, 0.75), 0.0, -s, c);
    ok = ok && close(dir(down, 0.0), s, 0.0, -c) &&
         close(dir(down, 0.25), 0.0, -s, -c);
    // u_phi = 0 has no rounding in the azimuth: the y component is exact.
    ok = ok && same_bits(dir(up, 0.0).y, 0.0);

    for (const UnitVector3 &n :
         {UnitVector3{0.6, 0.0, 0.8}, UnitVector3{0.48, -0.6, 0.64},
          UnitVector3{-0.36, 0.48, -0.8}, UnitVector3{1.0, 0.0, 0.0}}) {
      const double sigma = n.z < 0 ? -1.0 : 1.0;
      const double a = -1.0 / (sigma + n.z);
      const double bb = n.x * n.y * a;
      const double e1[3] = {1.0 + sigma * n.x * n.x * a, sigma * bb,
                            -sigma * n.x};
      const double e2[3] = {bb, sigma + n.y * n.y * a, -n.y};
      // The retyped basis is orthonormal and right-handed: e1 x e2 = n.
      ok = ok &&
           detail::near_machine_abs(
               e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2], 1.0) &&
           detail::near_machine_abs(
               e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2], 1.0) &&
           detail::near_machine_abs(
               e1[0] * e2[0] + e1[1] * e2[1] + e1[2] * e2[2], 0.0) &&
           close({e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
                  e1[0] * e2[1] - e1[1] * e2[0]},
                 n.x, n.y, n.z);
      ok = ok && close(dir(n, 0.0), s * e1[0] + c * n.x, s * e1[1] + c * n.y,
                       s * e1[2] + c * n.z) &&
           close(dir(n, 0.25), s * e2[0] + c * n.x, s * e2[1] + c * n.y,
                 s * e2[2] + c * n.z);
    }
    b.add_boolean("diffusion.momentum.azimuth_convention", ok);
  }

  // Row 225 — f_free = 1 WITHOUT the atom flag (the continuous branch can
  // return it through its clamp) is not the pin: it samples the table
  // endpoint B_20 = 1.0000001 — finite, in range, a unit vector — and at
  // r = 0 it points backward (cos theta2 = -1), where the atom gives +1.
  {
    bool ok = true;
    for (const UnitVector3 &n : momentum_axes()) {
      for (const double r : momentum_r)
        for (const double u : {0.0, 0.3, 0.75}) {
          const DiffusionMomentum m =
              diffusion_momentum_direction(n, 1.0, false, r, u);
          const UnitVector3 &o = m.n_out;
          ok = ok && std::isfinite(m.cos_theta2) && m.cos_theta2 >= -1.0 &&
               m.cos_theta2 <= 1.0 &&
               std::fabs(m.cos_theta2 - ref_cos_theta2(1.0000001, r)) <=
                   tol_closed &&
               detail::near_machine_abs(
                   std::sqrt(o.x * o.x + o.y * o.y + o.z * o.z), 1.0);
        }
      const DiffusionMomentum back =
          diffusion_momentum_direction(n, 1.0, false, 0.0, 0.3);
      ok = ok && std::fabs(back.cos_theta2 + 1.0) <= tol_closed &&
           !same_vector_bits(back.n_out, n);
      const DiffusionMomentum pin =
          diffusion_momentum_direction(n, 1.0, true, 0.0, 0.3);
      ok = ok && same_bits(pin.cos_theta2, 1.0);
    }
    b.add_boolean("diffusion.momentum.nonatom_f1", ok);
  }

  // Row 226 — the direction in a device kernel agrees with the host: the
  // atom bitwise, the rest to 1e-12 (the math libraries differ) and still a
  // unit vector in range.
  {
    std::vector<MomentumCase> cases = grid;
    cases.insert(cases.end(), atoms.begin(), atoms.end());
    const std::vector<DiffusionMomentum> dev = device_momenta(cases);
    bool ok = dev.size() == cases.size();
    for (std::size_t i = 0; ok && i < cases.size(); ++i) {
      const DiffusionMomentum h = momentum_of(cases[i]);
      const DiffusionMomentum &g = dev[i];
      if (cases[i].atom)
        ok = same_bits(g.cos_theta2, h.cos_theta2) &&
             same_vector_bits(g.n_out, h.n_out);
      else
        ok = std::fabs(g.cos_theta2 - h.cos_theta2) <= tol_rtilde &&
             std::fabs(g.n_out.x - h.n_out.x) <= tol_rtilde &&
             std::fabs(g.n_out.y - h.n_out.y) <= tol_rtilde &&
             std::fabs(g.n_out.z - h.n_out.z) <= tol_rtilde &&
             g.cos_theta2 >= -1.0 && g.cos_theta2 <= 1.0;
    }
    b.add_boolean("diffusion.momentum.device_host_agreement", ok);
  }
}

// ---------------------------------------------------------------------------
// Row 227 — the diffusion-episode draw map [MCNX-TRP-07]
// ---------------------------------------------------------------------------

namespace {

// One wrapper input: the seed, the packet id, and the event counter before
// the episode.
struct UniformsCase {
  std::uint64_t S, q;
  int e0;
};

static_assert(std::is_trivially_copyable<UniformsCase>::value,
              "cases are copied to the device");

// Two consecutive diffusion episodes of one packet, and the counter after
// them.
struct UniformsPair {
  DiffusionUniforms first, second;
  int counter;
};

static_assert(std::is_trivially_copyable<UniformsPair>::value,
              "results are copied from the device");

// e0 = 0 (the first episode after creation), small counters, and large ones.
std::vector<UniformsCase> uniforms_cases() {
  const std::uint64_t S = 1296518744ull;
  const std::uint64_t q = 0x0123456789ABCDEFull;
  return {{S, q, 0},
          {S, q, 1},
          {S, q, 2},
          {S, q, 41},
          {S, q, 1000000},
          {S, q, 2147483000},
          {0ull, 0ull, 0},
          {0xFFFFFFFFFFFFFFFFull, 0xFFFFFFFFFFFFFFFFull, 7},
          {20260101ull, 1ull, 0},
          {20260101ull, 0x0000000100000002ull, 123456789}};
}

// Two calls of the wrapper on one counter, per case, in the execution space
// of the packet kernels.
std::vector<UniformsPair>
device_uniforms(const std::vector<UniformsCase> &cases) {
  const int count = int(cases.size());
  amrex::Gpu::DeviceVector<UniformsCase> cases_dev(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                   cases_dev.begin());
  amrex::Gpu::DeviceVector<UniformsPair> staging(count);

  const UniformsCase *const in = cases_dev.data();
  UniformsPair *const out = staging.data();
  amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE(int i) noexcept {
    int counter = in[i].e0;
    out[i].first = diffusion_uniforms(in[i].S, in[i].q, counter);
    out[i].second = diffusion_uniforms(in[i].S, in[i].q, counter);
    out[i].counter = counter;
  });
  amrex::Gpu::streamSynchronize(); // before cases_dev and staging go away

  std::vector<UniformsPair> got(count);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());
  return got;
}

// The five fields are the direct u(S, q, e, k) calls, k = 0..4 in field
// order, bitwise.
bool is_direct_draws(const DiffusionUniforms &d, const UniformsCase &c,
                     std::uint32_t e) noexcept {
  return d.e == e && same_bits(d.P, u(c.S, c.q, e, 0u)) &&
         same_bits(d.u1, u(c.S, c.q, e, 1u)) &&
         same_bits(d.u2, u(c.S, c.q, e, 2u)) &&
         same_bits(d.r, u(c.S, c.q, e, 3u)) &&
         same_bits(d.u_phi, u(c.S, c.q, e, 4u));
}

} // namespace

void append_diffusion_uniforms_rows(Battery &b) {
  // Row 227 — each call steps the event counter by exactly 1 and returns
  // u(S, q, e, k) for k = 0..4 in the order P, cos theta_f, phi_f, r, phi_2,
  // bitwise, on the host and in a device kernel; the named indices are that
  // order; and the five draws of an episode are distinct evaluations.
  const std::vector<UniformsCase> cases = uniforms_cases();
  const std::vector<UniformsPair> dev = device_uniforms(cases);
  bool ok = !cases.empty() && dev.size() == cases.size();
  ok = ok && draw_k_diffusion_P == 0u && draw_k_diffusion_cos_theta == 1u &&
       draw_k_diffusion_phi == 2u && draw_k_diffusion_r == 3u &&
       draw_k_diffusion_phi2 == 4u;
  for (std::size_t i = 0; ok && i < cases.size(); ++i) {
    const UniformsCase &c = cases[i];
    const std::uint32_t e1 = std::uint32_t(c.e0) + 1u;
    const std::uint32_t e2 = e1 + 1u;

    int counter = c.e0;
    const DiffusionUniforms h1 = diffusion_uniforms(c.S, c.q, counter);
    ok = counter == c.e0 + 1 && is_direct_draws(h1, c, e1);
    const DiffusionUniforms h2 = diffusion_uniforms(c.S, c.q, counter);
    ok = ok && counter == c.e0 + 2 && is_direct_draws(h2, c, e2);

    // The wrapper is a pure function of (S, q, counter): the same inputs give
    // the same five draws again.
    int again = c.e0;
    const DiffusionUniforms h1b = diffusion_uniforms(c.S, c.q, again);
    ok = ok && again == c.e0 + 1 && is_direct_draws(h1b, c, e1);

    const UniformsPair &g = dev[i];
    ok = ok && g.counter == c.e0 + 2 && is_direct_draws(g.first, c, e1) &&
         is_direct_draws(g.second, c, e2);

    // In range, and not one draw repeated across the five slots.
    const double v[5] = {h1.P, h1.u1, h1.u2, h1.r, h1.u_phi};
    for (int k = 0; k < 5; ++k) {
      ok = ok && v[k] >= 0.0 && v[k] < 1.0;
      for (int j = k + 1; j < 5; ++j)
        ok = ok && !same_bits(v[k], v[j]);
    }
  }
  b.add_boolean("diffusion.rng.draw_map", ok);
}

// ---------------------------------------------------------------------------
// Rows 228..234 — the two-leg position update [MCNX-TRP-09]
// ---------------------------------------------------------------------------

namespace {

// Synthetic vertex box for the leg operator: 5 x 5 x 5 vertices (indices
// 0..4, cells 0..3), anisotropic spacing and an off-origin prob_lo, ten
// fields in ADMBaseX component order (metric 6, lapse 1, shift 3) held in
// host buffers wrapped as Array4 views. The pattern of the geodesic rows'
// fixture (mcnux_selftest_geodesic.cxx), with two differences that the leg
// operator needs: prob_hi is set (the escape predicate reads it), and every
// row keeps the positions it gathers at inside cells 0..3 through an
// ExcursionBound, so no view is indexed out of range.
struct LegsVertexData {
  static constexpr int n = 5;
  static constexpr double prob_lo[3] = {-1.0, -0.5, 0.25};
  static constexpr double dx[3] = {0.25, 0.5, 0.375};
  std::vector<double> metric, lapse, shift; // component-major buffers

  // Every field is the affine function a + b . (x, y, z) of the vertex
  // coordinates (a, b per field from `coef`, ten rows of four). Constant
  // coefficients give bitwise constant data.
  explicit LegsVertexData(const double coef[10][4])
      : metric(std::size_t(n) * n * n * 6), lapse(std::size_t(n) * n * n),
        shift(std::size_t(n) * n * n * 3) {
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
          const double x = prob_lo[0] + i * dx[0];
          const double y = prob_lo[1] + j * dx[1];
          const double z = prob_lo[2] + k * dx[2];
          for (int c = 0; c < 10; ++c) {
            const double v =
                coef[c][0] + coef[c][1] * x + coef[c][2] * y + coef[c][3] * z;
            if (c < 6)
              metric[at(i, j, k, c)] = v;
            else if (c == 6)
              lapse[at(i, j, k, 0)] = v;
            else
              shift[at(i, j, k, c - 7)] = v;
          }
        }
  }

  static std::size_t at(int i, int j, int k, int c) {
    return std::size_t(i) +
           std::size_t(n) *
               (std::size_t(j) +
                std::size_t(n) * (std::size_t(k) + std::size_t(n) * c));
  }

  VertexMetricGather gather() const {
    const amrex::Dim3 lo{0, 0, 0}, hi{n, n, n}; // hi exclusive
    VertexMetricGather g{};
    g.metric = amrex::Array4<const amrex::Real>(metric.data(), lo, hi, 6);
    g.lapse = amrex::Array4<const amrex::Real>(lapse.data(), lo, hi, 1);
    g.shift = amrex::Array4<const amrex::Real>(shift.data(), lo, hi, 3);
    for (int d = 0; d < 3; ++d) {
      g.prob_lo[d] = prob_lo[d];
      g.prob_hi[d] = prob_lo[d] + (n - 1) * dx[d];
      g.dx[d] = dx[d];
    }
    return g;
  }
};

// Minkowski.
constexpr double legs_flat_coef[10][4] = {
    {1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
    {1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0},
    {1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0},
    {0.0, 0.0, 0.0, 0.0}};

// A curved analytic metric: affine in the coordinates, exact-binary
// coefficients, diagonally dominant with a positive lapse over the box, and
// a nonzero shift.
constexpr double legs_curved_coef[10][4] = {
    {1.25, 0.0625, -0.03125, 0.03125},   // gxx
    {0.0625, -0.03125, 0.03125, 0.0625}, // gxy
    {-0.03125, 0.0625, 0.03125, -0.0625}, // gxz
    {1.5, -0.125, 0.0625, 0.0625},       // gyy
    {0.03125, 0.0625, -0.0625, 0.03125}, // gyz
    {1.125, 0.0625, 0.125, -0.03125},    // gzz
    {0.875, 0.125, -0.0625, 0.0625},     // alp
    {0.125, -0.0625, 0.125, 0.0625},     // betax
    {-0.125, 0.0625, 0.0625, -0.125},    // betay
    {0.0625, 0.03125, -0.125, 0.0625},   // betaz
};

// The excursion bounds of the rows, all with the box above as the outer
// domain: the whole box, its inner 2^3 cells (so that leaving the bound
// inside the domain is reachable without indexing past the data), and the
// whole box with one ghost cell of allowance (never gathered in: used only
// for a position within the bound but outside the domain).
constexpr ExcursionBound legs_bound_full{{0, 0, 0}, {3, 3, 3}, {0, 0, 0}};
constexpr ExcursionBound legs_bound_inner{{1, 1, 1}, {2, 2, 2}, {0, 0, 0}};
constexpr ExcursionBound legs_bound_ghost{{0, 0, 0}, {3, 3, 3}, {1, 1, 1}};

// Start positions: cell (1, 1, 1), well inside; cell 2 and cell 3 in x.
constexpr double legs_x_mid[3] = {-0.55, 0.45, 0.95};
constexpr double legs_x_cell2[3] = {-0.3, 0.45, 0.95};
constexpr double legs_x_cell3[3] = {-0.1, 0.45, 0.95};

// The momentum a packet enters the episode with (arbitrary), and its
// fluid-frame energy.
constexpr double legs_p_in[3] = {0.3, -0.4, 0.5};
constexpr double legs_nu = 1.7;

// The frozen kinematics of the scattering cell: the metric gathered at the
// start position, the Valencia lift of the fluid velocity v^i there, its
// tetrad, and the spacetime metric the tetrad is built on.
struct LegsFluid {
  double alpha;
  double beta[3];
  double v[3];
  double u4[4];
  Tetrad tet;
  SpacetimeMetric gm;
};

LegsFluid legs_fluid(const VertexMetricGather &g, const double x[3],
                     const double v[3]) {
  const MetricSnapshot m = g(x[0], x[1], x[2]);
  LegsFluid f{};
  f.alpha = m.alpha;
  for (int d = 0; d < 3; ++d) {
    f.beta[d] = m.beta[d];
    f.v[d] = v[d];
  }
  valencia_four_velocity(m.alpha, m.beta, m.g, v, f.u4);
  f.tet = build_tetrad(m.alpha, m.beta, m.g, f.u4);
  f.gm = spacetime_metric_from_adm(m.alpha, m.beta, m.g);
  return f;
}

// One call of the operator from a start position, with the incoming
// momentum legs_p_in.
struct LegsRun {
  DiffusionLegs r;
  double x[3];
  double p[3];
};

LegsRun legs_run(const VertexMetricGather &g, const ExcursionBound &bound,
                 const double x0[3], const LegsFluid &fl, double f_free,
                 bool atom, double u1, double u2, double dt_rem) {
  LegsRun run{};
  for (int d = 0; d < 3; ++d) {
    run.x[d] = x0[d];
    run.p[d] = legs_p_in[d];
  }
  run.r = diffusion_legs(g, bound, run.x, run.p, fl.u4, fl.tet, fl.gm, legs_nu,
                         f_free, atom, u1, u2, dt_rem);
  return run;
}

bool same_bits3(const double a[3], const double b[3]) noexcept {
  return same_bits(a[0], b[0]) && same_bits(a[1], b[1]) &&
         same_bits(a[2], b[2]);
}

// One (f_free, atom) input of the operator sweeps.
struct LegsFraction {
  double f;
  bool atom;
};

// 0, the atom, the continuous-branch 1, non-representable fractions, and the
// doubles next to 0 and to 1.
std::vector<LegsFraction> legs_fractions() {
  return {{0.0, false},
          {1.0, true},
          {1.0, false},
          {0.1, false},
          {1.0 / 3.0, false},
          {0.5, false},
          {0.7, false},
          {std::nextafter(0.0, 1.0), false},
          {1e-9, false},
          {std::nextafter(1.0, 0.0), false}};
}

// Direction draws (u1, u2): generic, near both poles, and the equator.
constexpr double legs_draws[][2] = {{0.31, 0.11}, {0.77, 0.64}, {0.03, 0.93},
                                    {0.5, 0.37},  {0.999, 0.25}, {0.62, 0.8}};

// Non-representable remainders; the largest keeps every flat trajectory from
// legs_x_mid inside the inner cells of the box.
constexpr double legs_dts[] = {0.3, 0.1, 0.23456789};

double norm3(const double a[3]) {
  return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
}

} // namespace

void append_diffusion_legs_rows(Battery &b) {
  const LegsVertexData flat_data(legs_flat_coef);
  const LegsVertexData curved_data(legs_curved_coef);
  const VertexMetricGather flat = flat_data.gather();
  const VertexMetricGather curved = curved_data.gather();
  const std::vector<LegsFraction> fractions = legs_fractions();

  const double v_static[3] = {0.0, 0.0, 0.0};
  const double v_boosts[][3] = {{0.3, -0.2, 0.4}, {-0.6, 0.5, 0.1}};
  const double v_curved[3] = {0.2, -0.1, 0.15};

  // Row 228 — the two durations sum to Dt_rem bitwise and lie in [0, Dt_rem]:
  // f_free = 0, the atom, the continuous-branch 1, non-representable
  // fractions, the doubles next to 0 and 1, and a fine sweep k/997, times
  // non-representable, tiny, huge and zero remainders. The atom has t_adv = 0
  // and t_free = Dt_rem exactly, whatever f_free is passed with it; f_free =
  // 0 is all advection. t_free is within half an ulp of Dt_rem (absolute) of
  // f_free Dt_rem.
  {
    bool ok = true;
    int n = 0;
    std::vector<double> fs{0.0, 1.0, 0.1, 0.2, 0.3, 1.0 / 3.0, 0.5, 0.6, 0.7,
                           0.9, 2.0 / 3.0, 1e-20, 1e-9, 1.0 - 1e-9,
                           std::nextafter(0.0, 1.0), two_m53,
                           std::nextafter(1.0, 0.0)};
    for (int k = 0; k <= 997; ++k)
      fs.push_back(k / 997.0);
    const double dts[] = {0.3,     0.1,   0.7,   1.0 / 3.0, 0.23456789, 1e-3,
                          123.456, 1e-17, 1e300, 1e-300,    1.0,        0.0};
    for (const double dt : dts) {
      for (const double f : fs) {
        const DiffusionTimeSplit s = diffusion_time_split(f, false, dt);
        ok = ok && same_bits(s.t_adv + s.t_free, dt) && s.t_adv >= 0.0 &&
             s.t_adv <= dt && s.t_free >= 0.0 && s.t_free <= dt &&
             std::fabs(s.t_free - f * dt) <=
                 std::numeric_limits<double>::epsilon() * dt;
        ++n;
      }
      for (const double f : {1.0, 0.25, 0.0}) {
        const DiffusionTimeSplit s = diffusion_time_split(f, true, dt);
        ok = ok && same_bits(s.t_adv, 0.0) && same_bits(s.t_free, dt);
      }
      const DiffusionTimeSplit none = diffusion_time_split(0.0, false, dt);
      ok = ok && same_bits(none.t_adv, dt) && same_bits(none.t_free, 0.0);
      const DiffusionTimeSplit all = diffusion_time_split(1.0, false, dt);
      ok = ok && same_bits(all.t_adv, 0.0) && same_bits(all.t_free, dt);
    }
    b.add_boolean("diffusion.legs.time_split_exact", ok && n > 0);
  }

  // Row 229 — flat spacetime, static fluid: no advection (the advected
  // position is the start, bitwise) and the displacement is t_free n_f; the
  // reported durations are the split's, a free leg is taken exactly when
  // t_free > 0 and then leaves p = nu n_f; without one p is not written.
  {
    const LegsFluid fl = legs_fluid(flat, legs_x_mid, v_static);
    bool ok = same_bits(fl.u4[0], 1.0) && same_bits(fl.u4[1], 0.0) &&
              same_bits(fl.u4[2], 0.0) && same_bits(fl.u4[3], 0.0);
    int n_free = 0, n_none = 0;
    for (const double dt : legs_dts)
      for (const LegsFraction &fr : fractions)
        for (const auto &uu : legs_draws) {
          const LegsRun run = legs_run(flat, legs_bound_full, legs_x_mid, fl,
                                       fr.f, fr.atom, uu[0], uu[1], dt);
          const DiffusionLegs &r = run.r;
          const DiffusionTimeSplit s = diffusion_time_split(fr.f, fr.atom, dt);
          const UnitVector3 n = fluid_frame_direction(uu[0], uu[1]);
          const double nv[3] = {n.x, n.y, n.z};
          ok = ok && r.check.within() && r.check.dir == -1 && !r.left_domain &&
               same_bits(r.t_adv, s.t_adv) && same_bits(r.t_free, s.t_free) &&
               same_bits(r.n_f.x, n.x) && same_bits(r.n_f.y, n.y) &&
               same_bits(r.n_f.z, n.z) && same_bits3(r.x_adv, legs_x_mid) &&
               r.free_leg == (s.t_free > 0.0);
          for (int d = 0; d < 3; ++d) {
            ok = ok && detail::near_machine_abs(run.x[d] - legs_x_mid[d],
                                                s.t_free * nv[d]);
            if (r.free_leg)
              ok = ok && std::fabs(run.p[d] - legs_nu * nv[d]) <=
                             tol_closed * legs_nu;
          }
          if (r.free_leg) {
            ++n_free;
          } else {
            ++n_none;
            ok = ok && same_bits3(run.p, legs_p_in) &&
                 same_bits3(run.x, legs_x_mid);
          }
        }
    b.add_boolean("diffusion.legs.flat_static", ok && n_free > 0 && n_none > 0);
  }

  // Row 230 — flat spacetime, moving fluid: the advection displacement is
  // (u^i/u^t) t_adv (= v^i t_adv here), and the rest is the straight line of
  // the tetrad-mapped momentum over t_free at unit coordinate speed.
  {
    bool ok = true;
    int n = 0;
    for (const auto &v : v_boosts) {
      const LegsFluid fl = legs_fluid(flat, legs_x_mid, v);
      for (const double dt : legs_dts)
        for (const LegsFraction &fr : fractions)
          for (const auto &uu : legs_draws) {
            const LegsRun run = legs_run(flat, legs_bound_full, legs_x_mid, fl,
                                         fr.f, fr.atom, uu[0], uu[1], dt);
            const DiffusionLegs &r = run.r;
            const CoordinateMomentum cm = transform_to_coordinate_frame(
                fl.tet, fl.gm, legs_nu, fluid_frame_direction(uu[0], uu[1]));
            const double pm[3] = {cm.px, cm.py, cm.pz};
            ok = ok && r.check.within() && !r.left_domain &&
                 r.free_leg == (r.t_free > 0.0);
            double free_d[3];
            for (int d = 0; d < 3; ++d) {
              const double adv = r.x_adv[d] - legs_x_mid[d];
              ok = ok &&
                   detail::near_machine_abs(adv, fl.u4[d + 1] / fl.u4[0] *
                                                     r.t_adv) &&
                   detail::near_machine_abs(adv, v[d] * r.t_adv);
              free_d[d] = run.x[d] - r.x_adv[d];
              // Flat: p^i = p_i, and dx^i/dt = p^i/p^t.
              ok = ok && detail::near_machine_abs(free_d[d],
                                                  r.t_free * pm[d] / cm.pt);
              if (r.free_leg)
                ok = ok && detail::approx_eq(run.p[d], pm[d],
                                             detail::rtol_machine);
            }
            ok = ok && detail::near_machine_abs(norm3(free_d), r.t_free);
            if (fr.atom)
              ok = ok && same_bits3(r.x_adv, legs_x_mid);
            ++n;
          }
    }
    b.add_boolean("diffusion.legs.flat_boosted", ok && n > 0);
  }

  // Row 231 — the atom on the curved fixture, static and moving fluid: no
  // advection (t_adv and the advected position exact), and x and p are
  // bitwise those of a direct geodesic_step_cellwise call over Dt_rem with
  // the same tetrad-mapped momentum. It is keyed on the atom flag, whatever
  // f_free comes with it; a continuous-branch f_free = 1 gives the same
  // state. At least one case crosses a cell face.
  {
    bool ok = true;
    bool crossed = false, moved = false;
    for (const double *const v : {v_static, v_curved}) {
      const LegsFluid fl = legs_fluid(curved, legs_x_mid, v);
      for (const double dt : {0.2, 0.1234})
        for (const auto &uu : legs_draws) {
          double xr[3] = {legs_x_mid[0], legs_x_mid[1], legs_x_mid[2]};
          const CoordinateMomentum cm = transform_to_coordinate_frame(
              fl.tet, fl.gm, legs_nu, fluid_frame_direction(uu[0], uu[1]));
          double pr[3] = {cm.px, cm.py, cm.pz};
          const ExcursionCheck ref =
              geodesic_step_cellwise(curved, legs_bound_full, xr, pr, dt);
          ok = ok && ref.within();
          for (int d = 0; d < 3; ++d)
            crossed = crossed ||
                      std::floor((xr[d] - curved.prob_lo[d]) / curved.dx[d]) !=
                          std::floor((legs_x_mid[d] - curved.prob_lo[d]) /
                                     curved.dx[d]);
          moved = moved || !same_bits3(xr, legs_x_mid);

          for (const LegsFraction &fr :
               {LegsFraction{1.0, true}, LegsFraction{0.25, true},
                LegsFraction{1.0, false}}) {
            const LegsRun run = legs_run(curved, legs_bound_full, legs_x_mid,
                                         fl, fr.f, fr.atom, uu[0], uu[1], dt);
            const DiffusionLegs &r = run.r;
            ok = ok && r.check.within() && !r.left_domain && r.free_leg &&
                 same_bits(r.t_adv, 0.0) && same_bits(r.t_free, dt) &&
                 same_bits3(r.x_adv, legs_x_mid) && same_bits3(run.x, xr) &&
                 same_bits3(run.p, pr);
          }
        }
    }
    b.add_boolean("diffusion.legs.atom_pure_geodesic", ok && crossed && moved);
  }

  // Row 232 — r_d forced to 0 (f_free = 0, not the atom): the position is
  // x + (u^i/u^t) Dt_rem to 1e-14, with u^i/u^t retyped as alpha v^i -
  // beta^i; no free leg, so p is not written. Flat static and moving fluid,
  // and the curved fixture with a moving fluid and with v = 0 (where the
  // advection is the shift alone, and is not zero).
  {
    bool ok = true;
    bool shift_only_moves = false;
    struct Case {
      const VertexMetricGather *g;
      const double *v;
    };
    const Case cases[] = {{&flat, v_static},     {&flat, v_boosts[0]},
                          {&flat, v_boosts[1]},  {&curved, v_static},
                          {&curved, v_curved}};
    for (const Case &c : cases) {
      const LegsFluid fl = legs_fluid(*c.g, legs_x_mid, c.v);
      for (const double dt : {0.2, 0.1234})
        for (const auto &uu : legs_draws) {
          const LegsRun run = legs_run(*c.g, legs_bound_full, legs_x_mid, fl,
                                       0.0, false, uu[0], uu[1], dt);
          const DiffusionLegs &r = run.r;
          ok = ok && r.check.within() && !r.left_domain && !r.free_leg &&
               same_bits(r.t_adv, dt) && same_bits(r.t_free, 0.0) &&
               same_bits3(run.x, r.x_adv) && same_bits3(run.p, legs_p_in);
          for (int d = 0; d < 3; ++d) {
            const double want =
                legs_x_mid[d] + (fl.alpha * c.v[d] - fl.beta[d]) * dt;
            ok = ok && std::fabs(run.x[d] - want) <= tol_closed;
            if (c.g == &curved && c.v == v_static)
              shift_only_moves = shift_only_moves ||
                                 std::fabs(run.x[d] - legs_x_mid[d]) > 1e-3;
          }
        }
    }
    b.add_boolean("diffusion.legs.pure_advection", ok && shift_only_moves);
  }

  // Row 233 — the causal cap, on flat data (where it is the plain statement
  // |x - x_0| <= Dt_rem): static fluid, the two boosts and a fluid at 0.99 c,
  // over the fraction, direction and remainder sweeps; the bound is judged
  // at 1e-14 relative, and the atom reaches it.
  {
    bool ok = true;
    bool reached = false;
    int n = 0;
    const double v_fast[3] = {0.0, 0.99, 0.0};
    for (const double *const v :
         {v_static, v_boosts[0], v_boosts[1], v_fast}) {
      const LegsFluid fl = legs_fluid(flat, legs_x_mid, v);
      for (const double dt : legs_dts)
        for (const LegsFraction &fr : fractions)
          for (const auto &uu : legs_draws) {
            const LegsRun run = legs_run(flat, legs_bound_full, legs_x_mid, fl,
                                         fr.f, fr.atom, uu[0], uu[1], dt);
            const double disp[3] = {run.x[0] - legs_x_mid[0],
                                    run.x[1] - legs_x_mid[1],
                                    run.x[2] - legs_x_mid[2]};
            const double len = norm3(disp);
            ok = ok && run.r.check.within() && !run.r.left_domain &&
                 len <= dt * (1.0 + detail::rtol_machine);
            reached = reached || len >= dt * (1.0 - detail::rtol_machine);
            ++n;
          }
    }
    b.add_boolean("diffusion.legs.causal_cap", ok && reached && n > 0);
  }

  // Row 234 — a leg that leaves the allowed excursion returns that outcome.
  // n_f = +x through (u1, u2) = (0.5, 0); the moving fluid is v = 0.8 x.
  {
    bool ok = true;
    const double v_x[3] = {0.8, 0.0, 0.0};
    const double face_inner = -0.25; // upper x face of cell 2
    const double dt = 0.3;

    // (a) The advection leg leaves the bound inside the domain: Violation,
    // no free leg, nothing pushed, p not written.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_cell2, v_x);
      const LegsRun run = legs_run(flat, legs_bound_inner, legs_x_cell2, fl,
                                   0.25, false, 0.5, 0.0, dt);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.outcome == Excursion::Violation && r.check.dir == 0 &&
           !r.free_leg && !r.left_domain && r.t_free > 0.0 &&
           same_bits3(run.x, r.x_adv) && same_bits3(run.p, legs_p_in) &&
           run.x[0] > face_inner &&
           detail::near_machine_abs(run.x[0] - legs_x_cell2[0],
                                    0.8 * r.t_adv);
    }
    // (b) The free leg leaves the bound inside the domain: the push's
    // Violation, with the packet stopped at the face it crossed.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_cell2, v_static);
      const LegsRun run = legs_run(flat, legs_bound_inner, legs_x_cell2, fl,
                                   1.0, true, 0.5, 0.0, dt);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.outcome == Excursion::Violation && r.check.dir == 0 &&
           r.free_leg && !r.left_domain &&
           std::fabs(run.x[0] - face_inner) <= tol_rtilde &&
           run.x[0] < legs_x_cell2[0] + dt;
    }
    // (c) The advection leg leaves the domain: Escape, no free leg.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_cell3, v_x);
      const LegsRun run = legs_run(flat, legs_bound_full, legs_x_cell3, fl,
                                   0.25, false, 0.5, 0.0, dt);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.outcome == Excursion::Escape && r.check.dir == 0 &&
           !r.free_leg && r.left_domain && same_bits3(run.x, r.x_adv) &&
           same_bits3(run.p, legs_p_in) && run.x[0] >= flat.prob_hi[0];
    }
    // (d) The free leg leaves the domain: the push's Escape.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_cell3, v_static);
      const LegsRun run = legs_run(flat, legs_bound_full, legs_x_cell3, fl,
                                   1.0, true, 0.5, 0.0, dt);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.outcome == Excursion::Escape && r.check.dir == 0 &&
           r.free_leg && r.left_domain &&
           std::fabs(run.x[0] - flat.prob_hi[0]) <= tol_rtilde;
    }
    // (e) The advected position is within the bound (a ghost cell of
    // allowance) but outside the domain: no free leg although t_free > 0,
    // and nothing is gathered there.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_cell3, v_x);
      const LegsRun run = legs_run(flat, legs_bound_ghost, legs_x_cell3, fl,
                                   0.5, false, 0.5, 0.0, dt);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.within() && r.left_domain && !r.free_leg &&
           r.t_free > 0.0 && same_bits3(run.x, r.x_adv) &&
           same_bits3(run.p, legs_p_in) && run.x[0] >= flat.prob_hi[0];
    }
    // (f) Both legs inside the bound: Within.
    {
      const LegsFluid fl = legs_fluid(flat, legs_x_mid, v_boosts[0]);
      const LegsRun run = legs_run(flat, legs_bound_inner, legs_x_mid, fl,
                                   0.5, false, 0.31, 0.11, 0.1);
      const DiffusionLegs &r = run.r;
      ok = ok && r.check.within() && r.check.dir == -1 && r.free_leg &&
           !r.left_domain;
    }
    b.add_boolean("diffusion.legs.excursion_outcome", ok);
  }
}

// ---------------------------------------------------------------------------
// Rows 235..239 — the outgoing momentum and exchange [MCNX-TRP-10]
// ---------------------------------------------------------------------------

namespace {

// The fluid-frame energy of the exchange rows (O(1): the closeness predicate
// has an absolute floor of 1e-30) and the packet weight.
constexpr double exch_nu = 1.7;
constexpr double exch_N = 3.7;

// The fluid-frame direction of the incoming momentum: none of the n_f of
// legs_draws.
constexpr double exch_in_draw[2] = {0.83, 0.47};

// The (r, u_phi) draws of the sweeps.
constexpr double exch_r[] = {0.0, two_m53, 1e-3, 0.25, 0.5, 0.875,
                             1.0 - two_m53};
constexpr double exch_u_phi[] = {0.0, 0.125, 0.4, 0.71, 1.0 - two_m53};

// One frozen scattering cell: the kinematics of legs_fluid, the inverse
// spatial metric of the SAME gather (the null closure is judged against the
// metric the tetrad was built on), and an incoming momentum of fluid-frame
// energy exch_nu built through the same tetrad.
struct ExchangeCell {
  LegsFluid fl;
  InverseSpatialMetric gu;
  double pt_in;
  double p_in[3];
};

ExchangeCell exchange_cell(const VertexMetricGather &g, const double x[3],
                           const double v[3]) {
  ExchangeCell c{};
  c.fl = legs_fluid(g, x, v);
  c.gu = spatial_metric_inverse(g(x[0], x[1], x[2]).g);
  const CoordinateMomentum in = transform_to_coordinate_frame(
      c.fl.tet, c.fl.gm, exch_nu,
      fluid_frame_direction(exch_in_draw[0], exch_in_draw[1]));
  c.pt_in = in.pt;
  c.p_in[0] = in.px;
  c.p_in[1] = in.py;
  c.p_in[2] = in.pz;
  return c;
}

// One operator input, self-contained so that it can be copied to the device.
struct ExchangeCase {
  Tetrad tet;
  SpacetimeMetric gm;
  UnitVector3 n_f;
  double f_free;
  bool atom;
  double r, u_phi;
  double pt_in;
  double p_in[3];
};

static_assert(std::is_trivially_copyable<ExchangeCase>::value,
              "cases are copied to the device");

DiffusionExchange exchange_of(const ExchangeCell &c, const UnitVector3 &n_f,
                              double f_free, bool atom, double r,
                              double u_phi) {
  return diffusion_momentum_exchange(c.fl.tet, c.fl.gm, exch_nu, n_f, f_free,
                                     atom, r, u_phi, exch_N, c.pt_in, c.p_in);
}

// The fluid-frame components p^(a) of a coordinate momentum (p^t, p_i),
// through the lower p_mu and the tetrad legs: p_(a) = p_mu e^mu_(a), and
// p^(0) = -p_(0), p^(i) = p_(i).
void fluid_frame_components(const LegsFluid &fl, const CoordinateMomentum &p,
                            double out[4]) {
  const double lo[4] = {-fl.alpha * fl.alpha * p.pt + fl.beta[0] * p.px +
                            fl.beta[1] * p.py + fl.beta[2] * p.pz,
                        p.px, p.py, p.pz};
  for (int a = 0; a < 4; ++a) {
    double sum = 0.0;
    for (int mu = 0; mu < 4; ++mu)
      sum += lo[mu] * fl.tet.e[a][mu];
    out[a] = a == 0 ? -sum : sum;
  }
}

bool same_momentum_bits(const CoordinateMomentum &a,
                        const CoordinateMomentum &b) noexcept {
  return same_bits(a.pt, b.pt) && same_bits(a.px, b.px) &&
         same_bits(a.py, b.py) && same_bits(a.pz, b.pz);
}

bool same_delta_bits(const LedgerDelta &a, const LedgerDelta &b) noexcept {
  return same_bits(a.dPt, b.dPt) && same_bits(a.dPx, b.dPx) &&
         same_bits(a.dPy, b.dPy) && same_bits(a.dPz, b.dPz) &&
         same_bits(a.dL, b.dL);
}

// The operator over the cases, in the execution space of the packet kernels.
std::vector<DiffusionExchange>
device_exchanges(const std::vector<ExchangeCase> &cases) {
  const int count = int(cases.size());
  amrex::Gpu::DeviceVector<ExchangeCase> cases_dev(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                   cases_dev.begin());
  amrex::Gpu::DeviceVector<DiffusionExchange> staging(count);

  const ExchangeCase *const in = cases_dev.data();
  DiffusionExchange *const out = staging.data();
  amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE(int i) noexcept {
    out[i] = diffusion_momentum_exchange(
        in[i].tet, in[i].gm, exch_nu, in[i].n_f, in[i].f_free, in[i].atom,
        in[i].r, in[i].u_phi, exch_N, in[i].pt_in, in[i].p_in);
  });
  amrex::Gpu::streamSynchronize(); // before cases_dev and staging go away

  std::vector<DiffusionExchange> got(count);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());
  return got;
}

} // namespace

void append_diffusion_exchange_rows(Battery &b) {
  const LegsVertexData flat_data(legs_flat_coef);
  const LegsVertexData curved_data(legs_curved_coef);
  const VertexMetricGather flat = flat_data.gather();
  const VertexMetricGather curved = curved_data.gather();
  const std::vector<LegsFraction> fractions = legs_fractions();

  const double v_static[3] = {0.0, 0.0, 0.0};
  const double v_boost_a[3] = {0.3, -0.2, 0.4};
  const double v_boost_b[3] = {-0.6, 0.5, 0.1};
  const double v_curved[3] = {0.2, -0.1, 0.15};

  // The scattering cells: flat and static, flat and boosted (two boosts),
  // curved with a static and with a moving fluid.
  const ExchangeCell cells[] = {exchange_cell(flat, legs_x_mid, v_static),
                                exchange_cell(flat, legs_x_mid, v_boost_a),
                                exchange_cell(flat, legs_x_mid, v_boost_b),
                                exchange_cell(curved, legs_x_mid, v_static),
                                exchange_cell(curved, legs_x_mid, v_curved)};
  const int n_cells = int(sizeof cells / sizeof cells[0]);
  const int first_curved = 3;

  // The fixtures are what they claim to be: the flat static tetrad is the
  // identity frame (u = (1, 0, 0, 0)), the others are not, and the incoming
  // momentum has fluid-frame energy nu.
  bool fixtures = same_bits(cells[0].fl.u4[0], 1.0) &&
                  same_bits(cells[0].fl.u4[1], 0.0) &&
                  same_bits(cells[0].fl.u4[2], 0.0) &&
                  same_bits(cells[0].fl.u4[3], 0.0);
  for (int ic = 0; ic < n_cells; ++ic) {
    const ExchangeCell &c = cells[ic];
    if (ic > 0)
      fixtures = fixtures && !same_bits(c.fl.u4[0], 1.0);
    fixtures = fixtures &&
               detail::approx_eq(fluid_frame_energy(c.fl.alpha, c.fl.beta,
                                                    c.p_in, c.pt_in, c.fl.u4),
                                 exch_nu, detail::rtol_machine);
  }

  // Row 235 — nu recovery: -p.u of the outgoing momentum, with the u^mu and
  // the lapse and shift of the scattering cell, is nu to 1e-14 relative, on
  // every cell, over the fraction (atom included), n_f and (r, u_phi)
  // sweeps.
  {
    bool ok = fixtures;
    int n = 0;
    for (const ExchangeCell &c : cells)
      for (const LegsFraction &fr : fractions)
        for (const auto &uu : legs_draws)
          for (const double r : exch_r)
            for (const double u : exch_u_phi) {
              const DiffusionExchange x = exchange_of(
                  c, fluid_frame_direction(uu[0], uu[1]), fr.f, fr.atom, r, u);
              const double p_cov[3] = {x.p_out.px, x.p_out.py, x.p_out.pz};
              const double nu_back = fluid_frame_energy(
                  c.fl.alpha, c.fl.beta, p_cov, x.p_out.pt, c.fl.u4);
              ok = ok &&
                   detail::approx_eq(nu_back, exch_nu, detail::rtol_machine);
              ++n;
            }
    b.add_boolean("diffusion.exchange.nu_preserved", ok && n > 0);
  }

  // Row 236 — null closure: the outgoing p^t is sqrt(gamma^{ij} p_i p_j) /
  // alpha of the outgoing p_i, and alpha^2 (p^t)^2 = gamma^{ij} p_i p_j, to
  // 1e-14 relative, with the inverse metric of the scattering cell; same
  // sweeps.
  {
    bool ok = fixtures;
    int n = 0;
    for (const ExchangeCell &c : cells)
      for (const LegsFraction &fr : fractions)
        for (const auto &uu : legs_draws)
          for (const double r : exch_r)
            for (const double u : exch_u_phi) {
              const DiffusionExchange x = exchange_of(
                  c, fluid_frame_direction(uu[0], uu[1]), fr.f, fr.atom, r, u);
              const double pt = p_t_closure(x.p_out.px, x.p_out.py, x.p_out.pz,
                                            c.gu, c.fl.alpha);
              const double n2 =
                  momentum_norm2(c.gu, x.p_out.px, x.p_out.py, x.p_out.pz);
              ok = ok && x.p_out.pt > 0.0 &&
                   detail::approx_eq(pt, x.p_out.pt, detail::rtol_machine) &&
                   detail::approx_eq(c.fl.alpha * c.fl.alpha * x.p_out.pt *
                                         x.p_out.pt,
                                     n2, 2.0 * detail::rtol_machine);
              ++n;
            }
    b.add_boolean("diffusion.exchange.null_closure", ok && n > 0);
  }

  // Row 237 — the atom pin: with the atom flag the outgoing momentum is the
  // tetrad transform of nu (1, n_f), bitwise, and cos(theta2) is the literal
  // 1, whatever f_free, r and u_phi come with the flag, on every cell and
  // every axis (poles included). Read back in the fluid frame it is
  // nu (1, n_f) to 1e-14; on the flat static cell it is nu n_f itself with
  // p^t = nu, exactly. The pin is keyed on the flag: a continuous-branch f_free = 1
  // gives another momentum.
  {
    bool ok = fixtures;
    int n = 0;
    bool flagless_differs = true;
    for (int ic = 0; ic < n_cells; ++ic) {
      const ExchangeCell &c = cells[ic];
      for (const UnitVector3 &n_f : momentum_axes()) {
        const CoordinateMomentum want =
            transform_to_coordinate_frame(c.fl.tet, c.fl.gm, exch_nu, n_f);
        const double nv[3] = {n_f.x, n_f.y, n_f.z};
        for (const double f : {1.0, 0.25, 0.0})
          for (const double r : {0.0, two_m53, 0.5, 1.0 - two_m53})
            for (const double u : {0.0, 0.25, 0.6, 1.0 - two_m53}) {
              const DiffusionExchange x = exchange_of(c, n_f, f, true, r, u);
              ok = ok && same_momentum_bits(x.p_out, want) &&
                   same_bits(x.cos_theta2, 1.0);
              double pf[4];
              fluid_frame_components(c.fl, x.p_out, pf);
              ok = ok && std::fabs(pf[0] - exch_nu) <= tol_closed * exch_nu;
              for (int d = 0; d < 3; ++d)
                ok = ok && std::fabs(pf[d + 1] - exch_nu * nv[d]) <=
                               tol_closed * exch_nu;
              // Value-exact (==, not bitwise: a zero component of n_f may
              // carry either sign).
              if (ic == 0)
                ok = ok && x.p_out.pt == exch_nu &&
                     x.p_out.px == exch_nu * n_f.x &&
                     x.p_out.py == exch_nu * n_f.y &&
                     x.p_out.pz == exch_nu * n_f.z;
              ++n;
            }
        const DiffusionExchange cont =
            exchange_of(c, n_f, 1.0, false, 0.5, 0.3);
        flagless_differs = flagless_differs &&
                           !same_momentum_bits(cont.p_out, want) &&
                           cont.cos_theta2 < 1.0;
      }
    }
    b.add_boolean("diffusion.exchange.atom_pin",
                  ok && flagless_differs && n > 0);
  }

  // Row 238 — one effective scattering: the exchange is, field for field and
  // bitwise, scattering_delta of the incoming (p^t, p_i) and an outgoing
  // momentum computed here from the direction law and the transform (in
  // first, out second), which is also the operator's p_out and cos(theta2),
  // bitwise; it is N (p_out - p_in) retyped, to 1e-14; dL is exactly 0; it
  // is linear in the weight. On the atom with p_in not along n_f the
  // exchange is not zero (the momentum the legs pushed along n_f is not what
  // is tallied), and with p_in the transform of n_f itself it is exactly
  // zero. The operator has no writable weight and no species: both are
  // unchanged by construction (static_assert on the signature).
  {
    bool ok = fixtures;
    int n = 0, n_atom = 0;
    for (const ExchangeCell &c : cells)
      for (const LegsFraction &fr : fractions)
        for (const auto &uu : legs_draws) {
          const UnitVector3 n_f = fluid_frame_direction(uu[0], uu[1]);
          for (const double r : exch_r)
            for (const double u : exch_u_phi) {
              const DiffusionExchange x =
                  exchange_of(c, n_f, fr.f, fr.atom, r, u);
              const DiffusionMomentum m =
                  diffusion_momentum_direction(n_f, fr.f, fr.atom, r, u);
              const CoordinateMomentum out = transform_to_coordinate_frame(
                  c.fl.tet, c.fl.gm, exch_nu, m.n_out);
              const LedgerDelta want =
                  scattering_delta(exch_N, c.pt_in, c.p_in[0], c.p_in[1],
                                   c.p_in[2], out.pt, out.px, out.py, out.pz);
              ok = ok && same_momentum_bits(x.p_out, out) &&
                   same_bits(x.cos_theta2, m.cos_theta2) &&
                   same_delta_bits(x.delta, want) &&
                   same_bits(x.delta.dL, 0.0);

              const double scale = tol_closed * exch_N * exch_nu;
              ok = ok &&
                   std::fabs(x.delta.dPt - exch_N * (out.pt - c.pt_in)) <=
                       scale &&
                   std::fabs(x.delta.dPx - exch_N * (out.px - c.p_in[0])) <=
                       scale &&
                   std::fabs(x.delta.dPy - exch_N * (out.py - c.p_in[1])) <=
                       scale &&
                   std::fabs(x.delta.dPz - exch_N * (out.pz - c.p_in[2])) <=
                       scale;

              // Twice the weight: twice the exchange, exactly.
              const DiffusionExchange x2 = diffusion_momentum_exchange(
                  c.fl.tet, c.fl.gm, exch_nu, n_f, fr.f, fr.atom, r, u,
                  2.0 * exch_N, c.pt_in, c.p_in);
              ok = ok && same_momentum_bits(x2.p_out, x.p_out) &&
                   same_bits(x2.delta.dPt, 2.0 * x.delta.dPt) &&
                   same_bits(x2.delta.dPx, 2.0 * x.delta.dPx) &&
                   same_bits(x2.delta.dPy, 2.0 * x.delta.dPy) &&
                   same_bits(x2.delta.dPz, 2.0 * x.delta.dPz) &&
                   same_bits(x2.delta.dL, 0.0);

              if (fr.atom) {
                const double big = 1e-3 * exch_N * exch_nu;
                ok = ok && (std::fabs(x.delta.dPx) > big ||
                            std::fabs(x.delta.dPy) > big ||
                            std::fabs(x.delta.dPz) > big);
                // p_in along n_f: no exchange at all.
                const CoordinateMomentum along = transform_to_coordinate_frame(
                    c.fl.tet, c.fl.gm, exch_nu, n_f);
                const double p_along[3] = {along.px, along.py, along.pz};
                const DiffusionExchange none = diffusion_momentum_exchange(
                    c.fl.tet, c.fl.gm, exch_nu, n_f, fr.f, true, r, u, exch_N,
                    along.pt, p_along);
                ok = ok && none.delta.dPt == 0.0 && none.delta.dPx == 0.0 &&
                     none.delta.dPy == 0.0 && none.delta.dPz == 0.0 &&
                     same_bits(none.delta.dL, 0.0);
                ++n_atom;
              }
              ++n;
            }
        }
    b.add_boolean("diffusion.exchange.one_scattering",
                  ok && n > 0 && n_atom > 0);
  }

  // Row 239 — the operator in a device kernel agrees with the host: p_out
  // and the exchange to 1e-12 of their scale (the math libraries and the
  // contraction of the transform differ), cos(theta2) to 1e-12 and the
  // literal 1 on the atom, dL exactly 0.
  {
    std::vector<ExchangeCase> cases;
    for (const ExchangeCell &c : cells)
      for (const LegsFraction &fr : fractions)
        for (const auto &uu : legs_draws)
          for (const double r : exch_r)
            for (const double u : exch_u_phi) {
              ExchangeCase k{};
              k.tet = c.fl.tet;
              k.gm = c.fl.gm;
              k.n_f = fluid_frame_direction(uu[0], uu[1]);
              k.f_free = fr.f;
              k.atom = fr.atom;
              k.r = r;
              k.u_phi = u;
              k.pt_in = c.pt_in;
              for (int d = 0; d < 3; ++d)
                k.p_in[d] = c.p_in[d];
              cases.push_back(k);
            }
    const std::vector<DiffusionExchange> dev = device_exchanges(cases);
    bool ok = fixtures && dev.size() == cases.size() && !cases.empty();
    const double tol_p = tol_rtilde * exch_nu;
    const double tol_d = tol_rtilde * exch_N * exch_nu;
    for (std::size_t i = 0; ok && i < cases.size(); ++i) {
      const ExchangeCase &k = cases[i];
      const DiffusionExchange h = diffusion_momentum_exchange(
          k.tet, k.gm, exch_nu, k.n_f, k.f_free, k.atom, k.r, k.u_phi, exch_N,
          k.pt_in, k.p_in);
      const DiffusionExchange &g = dev[i];
      ok = std::fabs(g.p_out.pt - h.p_out.pt) <= tol_p &&
           std::fabs(g.p_out.px - h.p_out.px) <= tol_p &&
           std::fabs(g.p_out.py - h.p_out.py) <= tol_p &&
           std::fabs(g.p_out.pz - h.p_out.pz) <= tol_p &&
           std::fabs(g.delta.dPt - h.delta.dPt) <= tol_d &&
           std::fabs(g.delta.dPx - h.delta.dPx) <= tol_d &&
           std::fabs(g.delta.dPy - h.delta.dPy) <= tol_d &&
           std::fabs(g.delta.dPz - h.delta.dPz) <= tol_d &&
           same_bits(g.delta.dL, 0.0) &&
           std::fabs(g.cos_theta2 - h.cos_theta2) <= tol_rtilde &&
           (!k.atom || same_bits(g.cos_theta2, 1.0));
    }
    b.add_boolean("diffusion.exchange.device_host_agreement", ok);
  }
}

} // namespace MCNuX
