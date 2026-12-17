// ---------------------------------------------------------------------------
// Rows 188..191 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the clamp counters of [MCNX-OPA-06] counted in device
// kernels and aggregated over launches ([MCNX-GPU-11]), through
// mcnux_table_range.hxx and mcnux_clamp.hxx, on the synthetic tables and probes
// of mcnux_synth_tables.hxx. The run tally is not touched here; the
// `clamp-diag` benchmark covers it.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_clamp.hxx"
#include "mcnux_synth_tables.hxx"
#include "mcnux_table_residency.hxx"

#include <AMReX_GpuContainers.H>

namespace MCNuX {

void append_clamp_rows(Battery &b) {
  constexpr int repeats = 100;
  const HostBaselineTables tables = synthetic_baseline_tables();
  const HostTableViews host = host_table_views(tables);
  const ResidentBaselineTables resident(host.views);
  const BaselineTableCoefficients base{resident.views()};

  // Row 188 — in-range states are evaluated without counting anything.
  {
    amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
    const ParityPoints points = parity_points();
    const EvaluationSummary s = evaluate_probes(
        {base, clamps.data()}, points.point, num_parity_points, repeats);
    b.add_boolean("clamp.device.inrange_zero",
                  s.nonfinite == 0 && s.nonzero > 0 &&
                      same_clamp_counters(clamp_counters_on_host(clamps),
                                          ClampCounters{}));
  }

  // Row 189 — two launches into one buffer count every clamp exactly once, on
  // the right axis, for every species (nu_x evaluates the Iso table twice).
  {
    amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
    const ClampProbes probes = clamp_probes();
    bool ok = true;
    for (int launch = 0; launch < 2; ++launch) {
      const EvaluationSummary s =
          evaluate_probes({base, clamps.data()}, probes.point,
                          num_clamp_states * NUM_SPECIES, repeats);
      ok = ok && s.nonfinite == 0 && s.nonzero > 0;
    }
    constexpr amrex::Long sweeps = 2 * repeats * NUM_SPECIES;
    constexpr ClampCounters one = clamps_per_species;
    constexpr ClampCounters want{sweeps * one.E, sweeps * one.rho,
                                 sweeps * one.T, sweeps * one.Ye};
    b.add_boolean(
        "clamp.device.exact_counts",
        ok && same_clamp_counters(clamp_counters_on_host(clamps), want));
  }

  // Row 190 — below the transparency floor nothing is counted, although every
  // other coordinate is out of range, and the coefficients are zero.
  {
    amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
    const FloorProbes probes = floor_probes();
    const EvaluationSummary s = evaluate_probes(
        {base, clamps.data()}, probes.point, NUM_SPECIES, repeats);
    b.add_boolean("clamp.device.floor_uncounted",
                  s.nonfinite == 0 && s.nonzero == 0 &&
                      same_clamp_counters(clamp_counters_on_host(clamps),
                                          ClampCounters{}));
  }

  // Row 191 — partial counts add axis by axis into the documented slots,
  // exactly, also beyond the 32-bit range.
  {
    constexpr amrex::Long big = amrex::Long(1) << 40;
    ClampCounters sum{};
    add_clamp_counters(sum, ClampCounters{1, 20, 300, 4000});
    add_clamp_counters(sum, ClampCounters{big, 2 * big, 3 * big, 4 * big});
    add_clamp_counters(sum, ClampCounters{5, 60, 700, 8000});
    b.add_boolean("clamp.aggregate.slots",
                  clamp_slot_value(sum, 0) == big + 6 &&
                      clamp_slot_value(sum, 1) == 2 * big + 80 &&
                      clamp_slot_value(sum, 2) == 3 * big + 1000 &&
                      clamp_slot_value(sum, 3) == 4 * big + 12000);
  }
}

} // namespace MCNuX
