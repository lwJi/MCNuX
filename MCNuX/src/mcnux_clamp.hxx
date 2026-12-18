#ifndef MCNUX_CLAMP_HXX
#define MCNUX_CLAMP_HXX

// Aggregation of the per-axis table-range clamp counters over device launches
// and transport steps ([MCNX-GPU-11] of specs/particle-container-and-gpu.md,
// [MCNX-OPA-06] "Diagnostics" of specs/opacity-eos-evaluation.md).
//
// The counting itself is RangedTableCoefficients (mcnux_table_range.hxx), with
// atomic increments. A routine that evaluates tables in kernels does this:
//
//   amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
//   const auto table = resident_table_coefficients(clamps.data());
//   ... any number of launches capturing `table` by value ...
//   amrex::Gpu::streamSynchronize();
//   fold_clamp_counters(clamps); // once
//
// The explicit ClampCounters{} is required: a DeviceVector constructed from a
// size alone is uninitialized.
//
// The run tally is rank-local, cumulative over the run and never reset.
// MCNuX_ClampDiag (mcnux_clamp.cxx) sums it over ranks into the gated grid
// array MCNuX::mcnux_clamp_diag. It is not checkpointed, so it restarts from
// zero on recovery.
//
// Free of cctk.h and CarpetX includes.

#include "mcnux_table_range.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_INT.H>

namespace MCNuX {

// Slot layout of MCNuX::mcnux_clamp_diag.
inline constexpr int clamp_num_slots = 4;
inline constexpr int clamp_slot_E = 0;
inline constexpr int clamp_slot_rho = 1;
inline constexpr int clamp_slot_T = 2;
inline constexpr int clamp_slot_Ye = 3;

constexpr amrex::Long clamp_slot_value(const ClampCounters &c,
                                       int slot) noexcept {
  switch (slot) {
  case clamp_slot_E:
    return c.E;
  case clamp_slot_rho:
    return c.rho;
  case clamp_slot_T:
    return c.T;
  default:
    return c.Ye;
  }
}

constexpr void add_clamp_counters(ClampCounters &sum,
                                  const ClampCounters &part) noexcept {
  sum.E += part.E;
  sum.rho += part.rho;
  sum.T += part.T;
  sum.Ye += part.Ye;
}

constexpr bool same_clamp_counters(const ClampCounters &a,
                                   const ClampCounters &b) noexcept {
  return a.E == b.E && a.rho == b.rho && a.T == b.T && a.Ye == b.Ye;
}

// Host value of a one-element device buffer. The kernels that count into it
// must have completed. Does not touch the run tally.
ClampCounters
clamp_counters_on_host(const amrex::Gpu::DeviceVector<ClampCounters> &buffer);

// Add such a buffer to the run tally, with the same precondition. The buffer is
// not cleared: fold it once.
void fold_clamp_counters(const amrex::Gpu::DeviceVector<ClampCounters> &buffer);

// This rank's totals since the start of the run.
const ClampCounters &clamp_run_tally();

namespace detail {

constexpr bool clamp_aggregation_holds() noexcept {
  ClampCounters sum{};
  add_clamp_counters(sum, ClampCounters{1, 20, 300, 4000});
  add_clamp_counters(sum, ClampCounters{5, 60, 700, 8000});
  return clamp_slot_value(sum, clamp_slot_E) == 6 &&
         clamp_slot_value(sum, clamp_slot_rho) == 80 &&
         clamp_slot_value(sum, clamp_slot_T) == 1000 &&
         clamp_slot_value(sum, clamp_slot_Ye) == 12000;
}

} // namespace detail

static_assert(sizeof(ClampCounters) == clamp_num_slots * sizeof(amrex::Long),
              "every clamp counter needs a slot in MCNuX::mcnux_clamp_diag");
static_assert(detail::clamp_aggregation_holds(),
              "clamp counters must add axis by axis, in the slot order E, rho, "
              "T, Ye ([MCNX-GPU-11])");

} // namespace MCNuX

#endif // MCNUX_CLAMP_HXX
