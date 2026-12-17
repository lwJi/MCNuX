// The run tally of table-range clamps ([MCNX-GPU-11] of
// specs/particle-container-and-gpu.md), its diagnostic writer MCNuX_ClampDiag,
// and the test fixture MCNuX_ClampFixture. See the header for how consumers
// count into it.

#include "mcnux_clamp.hxx"

#include "mcnux_synth_tables.hxx"
#include "mcnux_table_residency.hxx"

#include <AMReX_GpuDevice.H>
#include <AMReX_ParallelDescriptor.H>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Groups.h>
#include <cctk_Parameters.h>

#include <cstddef>

namespace MCNuX {

namespace {

ClampCounters g_clamp_tally{};

} // namespace

const ClampCounters &clamp_run_tally() { return g_clamp_tally; }

ClampCounters
clamp_counters_on_host(const amrex::Gpu::DeviceVector<ClampCounters> &buffer) {
  if (buffer.size() != 1)
    CCTK_VERROR("a clamp-counter buffer must have one element, not %zu",
                std::size_t(buffer.size()));
  ClampCounters host;
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, buffer.begin(), buffer.end(),
                   &host);
  return host;
}

void fold_clamp_counters(
    const amrex::Gpu::DeviceVector<ClampCounters> &buffer) {
  add_clamp_counters(g_clamp_tally, clamp_counters_on_host(buffer));
}

// Write the run totals over all ranks into MCNuX::mcnux_clamp_diag.
extern "C" void MCNuX_ClampDiag(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_ClampDiag;
  DECLARE_CCTK_PARAMETERS;

  const int gi = CCTK_GroupIndex("MCNuX::mcnux_clamp_diag");
  if (gi < 0)
    CCTK_VERROR("MCNuX::mcnux_clamp_diag is not a known group");
  const CCTK_INT *const *const sizes = CCTK_GroupSizesI(gi);
  if (!sizes || CCTK_GroupDimI(gi) != 1)
    CCTK_VERROR("MCNuX::mcnux_clamp_diag must be a 1-dimensional grid array");
  if (int(*sizes[0]) != clamp_num_slots)
    CCTK_VERROR("MCNuX::mcnux_clamp_diag has SIZE=%d but there are %d clamp "
                "counters (mcnux_clamp.hxx); the two must agree "
                "(MCNuX/interface.ccl)",
                int(*sizes[0]), clamp_num_slots);

  // Reduce a copy: the tally itself stays rank-local.
  amrex::Long total[clamp_num_slots];
  for (int i = 0; i < clamp_num_slots; ++i)
    total[i] = clamp_slot_value(clamp_run_tally(), i);
  amrex::ParallelDescriptor::ReduceLongSum(total, clamp_num_slots);

  for (int i = 0; i < clamp_num_slots; ++i)
    clamp_tally[i] = CCTK_REAL(total[i]);

  CCTK_VINFO("MCNuX table clamps since the start of the run: E %ld, rho %ld, "
             "T %ld, Ye %ld",
             long(total[clamp_slot_E]), long(total[clamp_slot_rho]),
             long(total[clamp_slot_T]), long(total[clamp_slot_Ye]));
}

// Known clamps for the `clamp-diag` benchmark, from the pinned probes on the
// synthetic tables: none in the first step (in-range states, and states below
// the transparency floor), and in every later step two launches of
// `repeats` sweeps over the out-of-range probes.
extern "C" void MCNuX_ClampFixture(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_ClampFixture;
  DECLARE_CCTK_PARAMETERS;

  constexpr int repeats = 100;

  // The fixture's own copy; never the run's resident tables.
  const HostBaselineTables tables = synthetic_baseline_tables();
  const HostTableViews host = host_table_views(tables);
  const ResidentBaselineTables resident(host.views);

  amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
  const RangedTableCoefficients table{
      BaselineTableCoefficients{resident.views()}, clamps.data()};

  // A zero count must not come from a broken evaluation.
  const auto check = [](const EvaluationSummary &s, bool transparent) {
    if (s.nonfinite != 0 || (s.nonzero == 0) != transparent)
      CCTK_VERROR("MCNuX clamp fixture: %ld evaluations are not finite and %ld "
                  "are nonzero, expected none and %s ([MCNX-OPA-06])",
                  long(s.nonfinite), long(s.nonzero),
                  transparent ? "none" : "some");
  };

  if (cctk_iteration <= 1) {
    const ParityPoints in_range = parity_points();
    const FloorProbes floor = floor_probes();
    check(evaluate_probes(table, in_range.point, num_parity_points, repeats),
          false);
    check(evaluate_probes(table, floor.point, NUM_SPECIES, repeats), true);
  } else {
    const ClampProbes probes = clamp_probes();
    for (int launch = 0; launch < 2; ++launch)
      check(evaluate_probes(table, probes.point, num_clamp_states * NUM_SPECIES,
                            repeats),
            false);
  }

  amrex::Gpu::streamSynchronize();
  fold_clamp_counters(clamps);
}

} // namespace MCNuX
