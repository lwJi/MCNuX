#ifndef MCNUX_SYNTH_TABLES_HXX
#define MCNUX_SYNTH_TABLES_HXX

// Small synthetic baseline tables, and the pinned probes of the clamp counters
// on them ([MCNX-OPA-06] of specs/opacity-eos-evaluation.md, [MCNX-GPU-11] of
// specs/particle-container-and-gpu.md). Shared by the unit self-test battery
// and the runtime fixture MCNuX_ClampFixture; CI has no production tables.
//
// Every query coordinate is clamped into the intersection of the three tables'
// ranges, which here is
//   E [0.2, 250] MeV, rho [3e6, 8e14] g/cm^3,
//   T [6e9, 6e11] K = about [0.517, 51.7] MeV, Ye [0.03, 0.59].

#include "mcnux_coefficients.hxx" // Coefficients, FluidState
#include "mcnux_table_load.hxx"
#include "mcnux_table_range.hxx"
#include "mcnux_table_residency.hxx" // ParityPoint
#include "mcnux_units.hxx"

#include <AMReX_INT.H>

#include <type_traits>

namespace MCNuX {

// Three tables without a table_defect() that share no extent in any position
// where the mapping could confuse two, and whose axes all cover the parity
// points. The EOS variables are in none of the consumed orders, between
// unrelated ones, and the index datasets are 1-based as in the production file.
HostBaselineTables synthetic_baseline_tables();

// Overwrite everything the host views point at with NaN. After an upload, a
// "device" pointer left on host memory then reads garbage on a CPU build too.
void poison_host_content(HostBaselineTables &tables, HostTableViews &host);

// ---------------------------------------------------------------------------
// Probes, each for every species. The in-range probes are parity_points().
// ---------------------------------------------------------------------------

inline constexpr int num_clamp_states = 5;
struct ClampProbes {
  ParityPoint point[num_clamp_states * NUM_SPECIES];
};

// Each state leaves the range only in the coordinates that differ from the
// in-range base state {10.5, {3.3e11, 2.3, 0.31}}. Finite densities can only be
// clamped from above: below the range the transparency floor applies.
constexpr ClampProbes clamp_probes() noexcept {
  constexpr struct {
    double E_MeV;
    FluidState state;
  } states[num_clamp_states] = {
      {400.0, {3.3e11, 2.3, 0.31}},  // E high
      {0.05, {3.3e11, 0.1, 0.31}},   // E low, T low
      {10.5, {3.3e11, 100.0, 0.31}}, // T high
      {400.0, {2.0e15, 0.1, 0.01}},  // E high, rho high, T low, Ye low
      {10.5, {3.3e11, 100.0, 0.7}},  // T high, Ye high
  };
  ClampProbes probes{};
  int n = 0;
  for (const auto &s : states)
    for (int i = 0; i < NUM_SPECIES; ++i)
      probes.point[n++] = {static_cast<Species>(i), s.E_MeV, s.state};
  return probes;
}

// Clamps per species in one sweep over those states (counted by hand from the
// comments above). Pairwise distinct, so that a swapped axis shows.
inline constexpr ClampCounters clamps_per_species{3, 1, 4, 2}; // E, rho, T, Ye

// Below the transparency floor, with every other coordinate out of range.
struct FloorProbes {
  ParityPoint point[NUM_SPECIES];
};
constexpr FloorProbes floor_probes() noexcept {
  FloorProbes probes{};
  for (int i = 0; i < NUM_SPECIES; ++i)
    probes.point[i] = {static_cast<Species>(i), 400.0,
                       FluidState{1.0e5, 100.0, 0.7}};
  return probes;
}

// ---------------------------------------------------------------------------
// Evaluation in a kernel
// ---------------------------------------------------------------------------

// What the evaluations returned, so that a clamp count cannot be right by
// accident of a broken evaluation.
struct EvaluationSummary {
  amrex::Long nonfinite = 0; // evaluations with a NaN or infinite coefficient
  amrex::Long nonzero = 0;   // evaluations with a nonzero coefficient
};

// One device launch that evaluates the `count` probes (a host array) `repeats`
// times each. Returns after the launch has completed.
EvaluationSummary evaluate_probes(const RangedTableCoefficients &table,
                                  const ParityPoint *probes, int count,
                                  int repeats);

static_assert(std::is_trivially_copyable<ClampProbes>::value &&
                  std::is_trivially_copyable<FloorProbes>::value &&
                  std::is_trivially_copyable<EvaluationSummary>::value,
              "probes and summaries are copied to and from the device");

} // namespace MCNuX

#endif // MCNUX_SYNTH_TABLES_HXX
