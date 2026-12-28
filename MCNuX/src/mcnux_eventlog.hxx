#ifndef MCNUX_EVENTLOG_HXX
#define MCNUX_EVENTLOG_HXX

// Per-packet event log of the sampling-episode loop, and the draw-map audit
// over it (specs/verification-suite-design.md [MCNX-VER-06],
// `interactions-fixedseed`: "per-packet event log written as TSV";
// specs/neutrino-matter-interactions.md [MCNX-INT-06] and its Verification
// bullets "Elasticity", "Discreteness", "Draw-map audit", "Determinism";
// specs/rng-and-statistical-acceptance.md [MCNX-RNG-06]: every event's type,
// drawn values and resulting packet state, in each packet's own order).
//
// One row per sampling episode. EpisodeAdvance (mcnux_advance.hxx) appends
// the row at the point the episode ends, so the driver and the creation-step
// remainder pass of MCNuX_Emission are covered by the same code. The log is
// off unless MCNuX::test_event_log: the sink's row pointer is null and the
// kernel branches on it, so the default path does no extra work.
//
// What the log can and cannot show. Each row holds the uniforms the kernel
// actually held for (q, e), and the audit recomputes u(S, q, e, k) from the
// logged key and compares bitwise. That proves which (q, e, k) each consumed
// value belongs to, that e advances by exactly 1 per episode, and that the
// direction pair appears on scattering episodes only. A draw made somewhere
// OUTSIDE the two wrapper call sites of EpisodeAdvance (episode_uniforms,
// scatter_uniforms) would not appear in any row; that stays an inspection
// item.
//
// The row has four uniform slots (k = 0..3). The diffusion leg of
// [MCNX-TRP-07] consumes five draws and will need a fifth slot or its own
// row kind.
//
// Nothing scheme-specific is logged (no relabeling fraction, no primed
// opacities): the `trp-alpha-limit` pair must produce identical logs
// ([MCNX-TRP-05]). Raw code-unit momenta are not logged either: they are of
// order 1e-59, far below the harness tolerance; the direction columns are
// p_i / p^t instead.
//
// Free of cctk.h and CarpetX includes.

#include "mcnux_interactions.hxx"

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>

#include <cstdint>
#include <type_traits>

namespace MCNuX {

// How an episode ended. Codes start at 1 so an all-zero table row is
// unambiguously empty. `escape` is the post-segment domain exit, which
// overrides whatever the competition returned ([MCNX-GPU-05]: a packet that
// has left takes part in no event).
inline constexpr int event_kind_scatter = 1;
inline constexpr int event_kind_absorb = 2;
inline constexpr int event_kind_cell_exit = 3;
inline constexpr int event_kind_step_end = 4;
inline constexpr int event_kind_escape = 5;

// Column layout of a row (and of MCNuX::mcnux_event_log, in this order).
inline constexpr int ev_col_q = 0;        // packet RNG key (exact in binary64)
inline constexpr int ev_col_e = 1;        // event counter of the episode
inline constexpr int ev_col_kind = 2;     // event_kind_*
inline constexpr int ev_col_ndraw = 3;    // draws consumed: 4 scatter, else 2
inline constexpr int ev_col_u0 = 4;       // k = 0, u_s
inline constexpr int ev_col_u1 = 5;       // k = 1, u_a
inline constexpr int ev_col_u2 = 6;       // k = 2, cos-theta draw, or -1
inline constexpr int ev_col_u3 = 7;       // k = 3, phi draw, or -1
inline constexpr int ev_col_species = 8;  // read from the packet at the event
inline constexpr int ev_col_w = 9;        // read from the packet at the event
inline constexpr int ev_col_nu = 10;      // incoming frozen nu, MeV
inline constexpr int ev_col_dt = 11;      // episode segment length
inline constexpr int ev_col_x = 12;       // post-episode position
inline constexpr int ev_col_y = 13;
inline constexpr int ev_col_z = 14;
inline constexpr int ev_col_dx = 15;      // post-episode p_i / p^t
inline constexpr int ev_col_dy = 16;
inline constexpr int ev_col_dz = 17;
inline constexpr int ev_col_res_nu = 18;  // scatter: |nu_out - nu| / nu
inline constexpr int ev_col_res_null = 19; // scatter: null-closure residual
inline constexpr int event_row_width = 20;

// The value of an undrawn uniform slot. Outside [0, 1), so it can never be
// mistaken for a draw.
inline constexpr double event_undrawn = -1.0;

// The elasticity / null-identity bound of
// specs/neutrino-matter-interactions.md, Verification, "Elasticity".
inline constexpr double event_residual_bound = 1.0e-14;

// Largest q a row can carry exactly.
inline constexpr std::uint64_t event_q_exact_limit = std::uint64_t{1} << 53;

struct EventRow {
  double v[event_row_width];
};

// Device-side sink. rows == nullptr means the log is off. count holds the
// number of append ATTEMPTS, which may exceed capacity; only attempts below
// capacity are stored, and the host fold aborts on any overflow, so nothing
// is ever silently truncated.
struct EventLogSink {
  double *rows; // capacity * event_row_width slots, or null
  int *count;   // one slot
  int capacity;

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool on() const noexcept {
    return rows != nullptr;
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
  append(const EventRow &r) const noexcept {
    const int slot = amrex::HostDevice::Atomic::FetchAdd(count, 1);
    if (slot < capacity)
      for (int c = 0; c < event_row_width; ++c)
        rows[long(slot) * event_row_width + c] = r.v[c];
  }
};

static_assert(std::is_trivially_copyable_v<EventLogSink> &&
                  std::is_trivially_copyable_v<EventRow>,
              "[MCNX-GPU-02] the event-log sink is captured by value into "
              "packet kernels");

// Build a row. u2/u3 are the direction uniforms the kernel held on a
// scattering episode; pass event_undrawn otherwise. p_dir is the post-episode
// lower momentum and pt the p^t it is paired with.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr EventRow
make_event_row(const std::uint64_t q, const std::uint32_t e, const int kind,
               const double u0, const double u1, const double u2,
               const double u3, const int species, const double w,
               const double nu_MeV, const double dt_event, const double x[3],
               const double p_dir[3], const double pt, const double res_nu,
               const double res_null) noexcept {
  EventRow r{};
  r.v[ev_col_q] = double(q);
  r.v[ev_col_e] = double(e);
  r.v[ev_col_kind] = double(kind);
  r.v[ev_col_ndraw] = kind == event_kind_scatter ? 4.0 : 2.0;
  r.v[ev_col_u0] = u0;
  r.v[ev_col_u1] = u1;
  r.v[ev_col_u2] = u2;
  r.v[ev_col_u3] = u3;
  r.v[ev_col_species] = double(species);
  r.v[ev_col_w] = w;
  r.v[ev_col_nu] = nu_MeV;
  r.v[ev_col_dt] = dt_event;
  r.v[ev_col_x] = x[0];
  r.v[ev_col_y] = x[1];
  r.v[ev_col_z] = x[2];
  r.v[ev_col_dx] = p_dir[0] / pt;
  r.v[ev_col_dy] = p_dir[1] / pt;
  r.v[ev_col_dz] = p_dir[2] / pt;
  r.v[ev_col_res_nu] = res_nu;
  r.v[ev_col_res_null] = res_null;
  return r;
}

// Per-row audit against the [MCNX-INT-06] map. Returns 0 for a conforming
// row, otherwise the code of the first violated rule.
inline constexpr int event_row_ok = 0;
inline constexpr int event_row_bad_key = 1;      // q or e not a valid key
inline constexpr int event_row_bad_kind = 2;     // unknown kind code
inline constexpr int event_row_bad_ndraw = 3;    // not 4 (scatter) / 2 (other)
inline constexpr int event_row_bad_channel = 4;  // u0/u1 != u(S,q,e,0/1)
inline constexpr int event_row_bad_direction = 5; // u2/u3 != u(S,q,e,2/3)
inline constexpr int event_row_extra_draw = 6;   // u2/u3 set, no scattering
inline constexpr int event_row_bad_residual = 7; // above the 1e-14 bound

constexpr int event_row_violation(const std::uint64_t S,
                                  const EventRow &r) noexcept {
  const double qd = r.v[ev_col_q];
  const double ed = r.v[ev_col_e];
  if (!(qd >= 1.0) || !(qd < double(event_q_exact_limit)) || !(ed >= 1.0) ||
      !(ed <= 4294967295.0))
    return event_row_bad_key;
  const std::uint64_t q = static_cast<std::uint64_t>(qd);
  const std::uint32_t e = static_cast<std::uint32_t>(ed);
  if (double(q) != qd || double(e) != ed)
    return event_row_bad_key;

  const double kd = r.v[ev_col_kind];
  if (kd != double(event_kind_scatter) && kd != double(event_kind_absorb) &&
      kd != double(event_kind_cell_exit) &&
      kd != double(event_kind_step_end) && kd != double(event_kind_escape))
    return event_row_bad_kind;
  const bool scatter = kd == double(event_kind_scatter);

  if (r.v[ev_col_ndraw] != (scatter ? 4.0 : 2.0))
    return event_row_bad_ndraw;

  // k = 0, 1: consumed at every episode start, in this order.
  const EpisodeUniforms eu = episode_uniforms(S, q, e);
  if (r.v[ev_col_u0] != eu.u_s || r.v[ev_col_u1] != eu.u_a)
    return event_row_bad_channel;

  // k = 2, 3: consumed only if the episode ends in scattering.
  if (scatter) {
    const ScatterUniforms su = scatter_uniforms(S, q, e);
    if (r.v[ev_col_u2] != su.u1 || r.v[ev_col_u3] != su.u2)
      return event_row_bad_direction;
    if (!(r.v[ev_col_res_nu] >= 0.0) ||
        !(r.v[ev_col_res_nu] <= event_residual_bound) ||
        !(r.v[ev_col_res_null] >= 0.0) ||
        !(r.v[ev_col_res_null] <= event_residual_bound))
      return event_row_bad_residual;
  } else {
    if (r.v[ev_col_u2] != event_undrawn || r.v[ev_col_u3] != event_undrawn)
      return event_row_extra_draw;
    if (r.v[ev_col_res_nu] != 0.0 || r.v[ev_col_res_null] != 0.0)
      return event_row_bad_residual;
  }
  return event_row_ok;
}

// Host side (mcnux_eventlog.cxx, the owner of the per-step record).

// Rows one pass may log: the declared SIZE of MCNuX::mcnux_event_log.
int event_log_capacity();

// Empty the per-step record. Called by MCNuX_EpisodeDriver only: the
// creation-step remainder pass runs later in the same step and adds to it.
void reset_event_log_step();

// Move one pass's device rows into the per-step record. Call after the
// pass's kernels are synchronized. Aborts if the pass attempted more rows
// than the buffer holds, if a q is not exact in binary64, or if the row
// counts disagree with the same pass's episode-audit buffer (rows = slot 11,
// scatter rows = slot 10, absorb rows = slot 13; layout in
// mcnux_advance.hxx).
void fold_event_log(const amrex::Gpu::DeviceVector<double> &rows_dev,
                    const amrex::Gpu::DeviceVector<int> &count_dev,
                    const amrex::Gpu::DeviceVector<double> &audit_dev,
                    const char *who);

// ---------------------------------------------------------------------------
// Compile-time selftests: the audit accepts conforming rows and REJECTS each
// kind of nonconforming one (an audit that cannot fail proves nothing).
// ---------------------------------------------------------------------------
namespace detail {

inline constexpr std::uint64_t evt_S = 1296518744u;
inline constexpr std::uint64_t evt_q = 5u;
inline constexpr std::uint32_t evt_e = 3u;

constexpr EventRow evt_row(const int kind, const std::uint32_t e_key,
                           const bool with_direction, const double res) {
  const EpisodeUniforms eu = episode_uniforms(evt_S, evt_q, e_key);
  const ScatterUniforms su = scatter_uniforms(evt_S, evt_q, e_key);
  const double x[3] = {0.125, -0.25, 0.5};
  const double p[3] = {0.0, 0.6, 0.8};
  return make_event_row(evt_q, evt_e, kind, eu.u_s, eu.u_a,
                        with_direction ? su.u1 : event_undrawn,
                        with_direction ? su.u2 : event_undrawn, 0, 1.25, 10.0,
                        0.0625, x, p, 1.0, res, res);
}

constexpr EventRow evt_with(EventRow r, const int col, const double value) {
  r.v[col] = value;
  return r;
}

constexpr EventRow evt_swapped(EventRow r, const int a, const int b) {
  const double t = r.v[a];
  r.v[a] = r.v[b];
  r.v[b] = t;
  return r;
}

inline constexpr EventRow evt_good_cell =
    evt_row(event_kind_cell_exit, evt_e, false, 0.0);
inline constexpr EventRow evt_good_scatter =
    evt_row(event_kind_scatter, evt_e, true, 2.0e-16);

} // namespace detail

static_assert(event_row_violation(detail::evt_S, detail::evt_good_cell) ==
                      event_row_ok &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_row(event_kind_step_end, detail::evt_e,
                                      false, 0.0)) == event_row_ok &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_row(event_kind_absorb, detail::evt_e, false,
                                      0.0)) == event_row_ok &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_row(event_kind_escape, detail::evt_e, false,
                                      0.0)) == event_row_ok,
              "[MCNX-INT-06] an eventless or absorbing episode consumes "
              "exactly k = 0, 1");
static_assert(event_row_violation(detail::evt_S, detail::evt_good_scatter) ==
                  event_row_ok,
              "[MCNX-INT-06] a scattering episode consumes k = 0, 1, 2, 3");
static_assert(detail::evt_good_cell.v[ev_col_ndraw] == 2.0 &&
                  detail::evt_good_scatter.v[ev_col_ndraw] == 4.0,
              "[MCNX-INT-06] two draws per eventless episode, four per "
              "scattering episode");
static_assert(event_row_violation(
                  detail::evt_S,
                  detail::evt_swapped(detail::evt_good_cell, ev_col_u0,
                                      ev_col_u1)) == event_row_bad_channel,
              "[MCNX-INT-06] the audit rejects swapped k = 0 / k = 1 draws");
static_assert(event_row_violation(
                  detail::evt_S,
                  detail::evt_swapped(detail::evt_good_scatter, ev_col_u2,
                                      ev_col_u3)) == event_row_bad_direction,
              "[MCNX-INT-06] the audit rejects swapped k = 2 / k = 3 draws");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_row(event_kind_cell_exit, detail::evt_e + 1,
                                      false, 0.0)) == event_row_bad_channel &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_e,
                                       double(detail::evt_e + 1))) ==
                      event_row_bad_channel,
              "[MCNX-INT-06] the audit rejects draws taken at a wrong e");
static_assert(event_row_violation(
                  detail::evt_S,
                  detail::evt_row(event_kind_cell_exit, detail::evt_e, true,
                                  0.0)) == event_row_extra_draw,
              "[MCNX-INT-06] the audit rejects direction draws on an "
              "eventless episode");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_ndraw,
                                       4.0)) == event_row_bad_ndraw &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_scatter, ev_col_ndraw,
                                       2.0)) == event_row_bad_ndraw,
              "[MCNX-INT-06] the audit rejects a wrong draw count");
static_assert(event_row_violation(
                  detail::evt_S,
                  detail::evt_row(event_kind_scatter, detail::evt_e, false,
                                  0.0)) == event_row_bad_direction,
              "[MCNX-INT-06] the audit rejects a scattering episode with "
              "only two draws");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_row(event_kind_scatter, detail::evt_e, true,
                                      2.0e-14)) == event_row_bad_residual &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_scatter,
                                       ev_col_res_null, 1.5e-14)) ==
                      event_row_bad_residual,
              "[MCNX-INT-04] the audit rejects an elasticity or null "
              "residual above 1e-14");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_kind,
                                       0.0)) == event_row_bad_kind &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_q,
                                       5.5)) == event_row_bad_key &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_e,
                                       0.0)) == event_row_bad_key,
              "the audit rejects an empty row and an inexact key");

} // namespace MCNuX

#endif // MCNUX_EVENTLOG_HXX
