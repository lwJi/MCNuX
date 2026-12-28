#ifndef MCNUX_EXCURSION_HXX
#define MCNUX_EXCURSION_HXX

// Per-step packet motion bound: the excursion-bound clause of [MCNX-GPU-05]
// (specs/particle-container-and-gpu.md), which is also what lets a deposit
// made past a box face reach the cell that owns it ([MCNX-HYD-02]).
//
// Between redistributions a packet stays in the tile of its STARTING BOX (the
// box owning its position at the start of the step, or the box of its creation
// cell), so every gather and deposit made for it indexes that box's arrays,
// which reach only g_d ghost cells past the box's valid cells [lo_d, hi_d].
// This header is the one definition of the measured quantity and of the bound
// for every mover (the geodesic push, the episode driver, the creation-step
// remainder pass of the emission loop):
//
//   e_d = max(lo_d - c_d, c_d - hi_d, 0)   excursion of containing cell c_d
//   G_d = g_d - m_d                        allowance; m_d = 0 for all the
//                                          baseline accesses (the eight
//                                          vertices of the containing cell,
//                                          the containing cell itself)
//   bound: e_d <= G_d in every direction d.
//
// It is measured on realized positions, relative to the starting box: motion
// inside the box has e_d = 0 however many cells it spans, so this is never a
// limit on the displacement from the starting cell or on dt.
//
// Every checked position or cell gets one of three outcomes from
// classify_cell below:
//   Within     e_d <= G_d in every direction: the caller proceeds unchanged
//              (the check adds no arithmetic to the packet's state);
//   Escape     beyond the bound and outside the outer domain: the escape
//              takes precedence — the caller makes no grid access for that
//              position, stops moving the packet and lets the escape path of
//              mcnux_advance.hxx tally and remove it;
//   Violation  beyond the bound inside the domain: the caller makes no grid
//              access for that position, stops moving and depositing the
//              packet and counts it (record_excursion); the mover's host side
//              then aborts the run (fold_excursion_guard). Nothing is clamped,
//              relocated or removed.
// The outside-the-domain test is outside_domain of mcnux_escape.hxx, applied
// to the CENTER of the classified cell: half a cell away from any roundoff,
// and the same for a position and for a cell index (the domain-exit test of
// the episode loop uses the cell center for the same reason).
//
// Cell indices are classified as doubles, compared BEFORE any cast to int, so
// that a NaN or an unrepresentably large position fails the bound instead of
// reaching an integer cast.

#include "mcnux_escape.hxx" // outside_domain

// AMReX_GpuAtomic.H does not compile on its own: it uses AMREX_FORCE_INLINE
// and, in device builds only, amrex::ignore_unused. <AMReX.H> provides both.
#include <AMReX.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_INT.H>

#include <cmath>
#include <limits>
#include <type_traits>

namespace MCNuX {

// The bound of one starting box: its valid cells [lo, hi] and the allowance G
// per direction, in whole cells. Built on the host per box (mcnux_gather.hxx)
// and captured by value into the packet kernels.
struct ExcursionBound {
  int lo[3];
  int hi[3];
  int G[3];
};

// G_d = g_d - m_d: g the smallest allocated ghost width among the grid
// functions the movers gather from or deposit into, m the number of cells
// beyond the containing cell of a checked position that an access made for it
// can index.
constexpr int excursion_allowance(const int g, const int m) noexcept {
  return g - m;
}

// e_d for the containing-cell index c (a whole number held as a double).
// NaN propagates, and then fails every comparison against G.
constexpr double excursion_cells(const double c, const int lo,
                                 const int hi) noexcept {
  if (!(c >= double(lo)))
    return double(lo) - c;
  if (!(c <= double(hi)))
    return c - double(hi);
  return 0.0;
}

enum class Excursion : int { Within = 0, Escape = 1, Violation = 2 };

// Outcome of one classification; dir is the first direction that fails the
// bound (-1 when within).
struct ExcursionCheck {
  Excursion outcome = Excursion::Within;
  int dir = -1;

  constexpr bool within() const noexcept {
    return outcome == Excursion::Within;
  }
};

// The one classifier: cell index c (whole numbers as doubles) against the
// bound of the starting box.
constexpr ExcursionCheck classify_cell(const ExcursionBound &b,
                                       const double c[3],
                                       const double prob_lo[3],
                                       const double prob_hi[3],
                                       const double dx[3]) noexcept {
  int dir = -1;
  for (int d = 0; d < 3; ++d) {
    if (!(excursion_cells(c[d], b.lo[d], b.hi[d]) <= double(b.G[d]))) {
      dir = d;
      break;
    }
  }
  if (dir < 0)
    return ExcursionCheck{};
  const double mid[3] = {prob_lo[0] + (c[0] + 0.5) * dx[0],
                         prob_lo[1] + (c[1] + 0.5) * dx[1],
                         prob_lo[2] + (c[2] + 0.5) * dx[2]};
  return ExcursionCheck{outside_domain(mid, prob_lo, prob_hi)
                            ? Excursion::Escape
                            : Excursion::Violation,
                        dir};
}

// A cell index already held as ints (an anchor after the entry adjustment of
// the movers).
constexpr ExcursionCheck classify_cell(const ExcursionBound &b, const int ic[3],
                                       const double prob_lo[3],
                                       const double prob_hi[3],
                                       const double dx[3]) noexcept {
  const double c[3] = {double(ic[0]), double(ic[1]), double(ic[2])};
  return classify_cell(b, c, prob_lo, prob_hi, dx);
}

// A position: its containing cell by the floor expression of the gathers
// (VertexMetricGather, CellFluidGather), on the unshifted position.
AMREX_GPU_HOST_DEVICE inline ExcursionCheck
classify_position(const ExcursionBound &b, const double x[3],
                  const double prob_lo[3], const double prob_hi[3],
                  const double dx[3]) noexcept {
  using std::floor;
  const double c[3] = {floor((x[0] - prob_lo[0]) / dx[0]),
                       floor((x[1] - prob_lo[1]) / dx[1]),
                       floor((x[2] - prob_lo[2]) / dx[2])};
  return classify_cell(b, c, prob_lo, prob_hi, dx);
}

// The step record: one count of violating packets per direction, each packet
// counted once, under the first direction in which it failed. One buffer per
// mover and step, shared by all its tiles.
inline constexpr int excursion_num_slots = 3;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
record_excursion(amrex::Long *const counts, const ExcursionCheck &c) noexcept {
  amrex::Gpu::Atomic::AddNoRet(&counts[c.dir], amrex::Long(1));
}

// Host-side fold of one mover's step record (defined in mcnux_excursion.cxx):
// aborts the run when any count is nonzero, naming the packet count, the
// bound G_d in cells, the direction and the mover `who`. Call it after the
// mover's kernels are synchronized and before anything else consumes the
// step's packets or source terms (ghost fold, Redistribute, the other folds).
void fold_excursion_guard(const amrex::Gpu::DeviceVector<amrex::Long> &counts,
                          const int G[3], const char *who);

static_assert(std::is_trivially_copyable_v<ExcursionBound> &&
                  std::is_trivially_copyable_v<ExcursionCheck>,
              "[MCNX-GPU-02] the excursion bound is captured by value into "
              "packet kernels and must be trivially copyable");

// ---------------------------------------------------------------------------
// Compile-time verification
// ---------------------------------------------------------------------------

namespace detail {

// A box of valid cells [8, 15] x [0, 7]^2 on the domain [-2, 2] x [-1, 1]^2
// with dx = 0.25 (the right-hand box of the two-box benchmarks) and one ghost
// cell: its lower x face is a box face, the other five are domain faces.
//
// No NaN case here: a NaN operand is not a constant expression for the device
// compilers (amdclang++ rejects NaN-producing arithmetic, nvcc any comparison
// of a NaN), so that case is row 198 of the runtime battery
// (mcnux_selftest_excursion.cxx).
constexpr bool excursion_classes_hold() noexcept {
  constexpr ExcursionBound b{{8, 0, 0}, {15, 7, 7}, {1, 1, 1}};
  constexpr double lo[3] = {-2.0, -1.0, -1.0};
  constexpr double hi[3] = {2.0, 1.0, 1.0};
  constexpr double dx[3] = {0.25, 0.25, 0.25};
  constexpr int inside[3] = {15, 0, 7};
  constexpr int ghost[3] = {7, 4, 4};     // one cell into the neighbour
  constexpr int beyond[3] = {6, 4, 4};    // two cells: in-domain violation
  constexpr int left[3] = {17, 4, 4};     // two cells past the domain face
  constexpr int left_y[3] = {7, -2, 4};   // within in x, escaped in y
  constexpr int outer[3] = {16, -1, 8};   // first ghost layer, outside
  constexpr double huge[3] = {12.0, 4.0, 1.0e300};
  const ExcursionCheck c_beyond = classify_cell(b, beyond, lo, hi, dx);
  const ExcursionCheck c_left = classify_cell(b, left, lo, hi, dx);
  const ExcursionCheck c_left_y = classify_cell(b, left_y, lo, hi, dx);
  const ExcursionCheck c_huge = classify_cell(b, huge, lo, hi, dx);
  return classify_cell(b, inside, lo, hi, dx).within() &&
         classify_cell(b, inside, lo, hi, dx).dir == -1 &&
         classify_cell(b, ghost, lo, hi, dx).within() &&
         classify_cell(b, outer, lo, hi, dx).within() &&
         c_beyond.outcome == Excursion::Violation && c_beyond.dir == 0 &&
         c_left.outcome == Excursion::Escape && c_left.dir == 0 &&
         c_left_y.outcome == Excursion::Escape && c_left_y.dir == 1 &&
         c_huge.outcome == Excursion::Escape && c_huge.dir == 2;
}

} // namespace detail

static_assert(excursion_cells(8.0, 8, 15) == 0.0 &&
                  excursion_cells(15.0, 8, 15) == 0.0 &&
                  excursion_cells(11.0, 8, 15) == 0.0 &&
                  excursion_cells(3.0, 3, 3) == 0.0,
              "motion inside the starting box has zero excursion however many "
              "cells it spans ([MCNX-GPU-05])");
static_assert(excursion_cells(7.0, 8, 15) == 1.0 &&
                  excursion_cells(17.0, 8, 15) == 2.0 &&
                  excursion_cells(-3.0, 0, 7) == 3.0,
              "the excursion is counted in whole cells past the nearest valid "
              "cell of the starting box: lo - 1 gives 1, hi + 2 gives 2");
static_assert(excursion_allowance(1, 0) == 1 && excursion_allowance(3, 0) == 3 &&
                  excursion_allowance(2, 1) == 1 &&
                  excursion_allowance(1, 1) == 0,
              "G = g - m: the baseline accesses have m = 0, so the bound is "
              "the ghost width");
static_assert(detail::excursion_classes_hold(),
              "classify_cell: within the bound proceeds (also in the first "
              "ghost layer outside the domain); beyond it an out-of-domain "
              "cell is an escape and an in-domain cell a violation");

} // namespace MCNuX

#endif // MCNUX_EXCURSION_HXX
