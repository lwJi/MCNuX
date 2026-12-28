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
// The row has five uniform slots (k = 0..4). A discrete episode fills two
// (four if it ends in scattering); the diffusion episode of [MCNX-TRP-07]
// fills all five and has its own row kind. No production code emits a
// diffusion row yet; the schema and the per-row audit are ready for it.
//
// A discrete row also carries the four inputs of the [MCNX-INT-02]
// competition it resolved (dt_rem at episode start, the inflated cell-exit
// bound, the two sampled channel times), so the outcome and the segment
// length can be recomputed from the row alone. A time that never fires
// (+inf) is stored as the finite sentinel event_dt_never: the log never
// holds a non-finite value (the harness TSV comparison has no tolerance on a
// line containing `inf`).
//
// No relabeling fraction and no opacity (primed or not) is logged. dt_s and
// dt_a are the sampled times of the ACTIVE law: at alpha = 1 they are
// bitwise equal to the explicit leg's (trp_alpha_fixed = 1.0 gives
// 1.0*kappa_a and kappa_s + 0.0*kappa_a), so the `trp-alpha-limit` pair
// still produces identical logs ([MCNX-TRP-05]); in `trp-relabel-fixedseed`
// they are legitimately the primed-law values. Raw code-unit momenta are not
// logged either: they are of order 1e-59, far below the harness tolerance;
// the direction columns are p_i / p^t instead.
//
// Row-less loop exits. A row is an episode whose segment COMPLETED. Three
// exits of the episode loop end a packet's step without one:
//  (a) the ghost-cell domain exit at the loop top: before the e increment,
//      no draw; the packet is tallied as an escape;
//  (b) the excursion breaks at episode start (classify_position) and at
//      classify_cell: before the e increment, no draw;
//  (c) the RK4 stage excursion: e and k = 0, 1 are consumed, the segment is
//      discarded whole, the episode is not counted in audit slot 11, and the
//      packet is removed (Escape) or the run is fatal (Violation).
// These are exempt by decision, not by omission: a row for (a) or (b) would
// have no new e and no draws, breaking the e + 1 rule, the draw-count rule
// and the (q, e) sort key; and after any of the three the packet logs no
// later row, so no gap in e is ever observable. A packet's rows in a step
// therefore end with step-end, absorb or escape, OR the packet never logs
// another row. The kind codes leave room for a row-less-exit kind later
// without widening the row.
//
// Free of cctk.h and CarpetX includes.

#include "mcnux_interactions.hxx"

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>

#include <cstdint>
#include <limits>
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
// A diffusion episode ([MCNX-TRP-07]): five draws at one e. Kinds 1..5 are
// the "discrete" rows.
inline constexpr int event_kind_diffusion = 6;

// Column layout of a row (and of MCNuX::mcnux_event_log, in this order).
inline constexpr int ev_col_q = 0;        // packet RNG key (exact in binary64)
inline constexpr int ev_col_e = 1;        // event counter of the episode
inline constexpr int ev_col_kind = 2;     // event_kind_*
inline constexpr int ev_col_ndraw = 3;    // 4 scatter, 5 diffusion, else 2
// Uniform slots. Discrete rows / diffusion rows:
inline constexpr int ev_col_u0 = 4;       // k = 0, u_s / P
inline constexpr int ev_col_u1 = 5;       // k = 1, u_a / cos theta_f draw
inline constexpr int ev_col_u2 = 6;       // k = 2, cos-theta draw or -1 / phi_f
inline constexpr int ev_col_u3 = 7;       // k = 3, phi draw or -1 / r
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
// Appended columns (never inserted: columns 0..19 keep their positions).
inline constexpr int ev_col_u4 = 20;      // k = 4: -1 on discrete rows / phi_2
// The inputs of the [MCNX-INT-02] competition of a discrete row, coordinate
// time in code units, stored through event_time_encode. On a diffusion row
// these four slots and the two residual slots are kind-specific payload,
// assigned by the diffusion-episode writer; the audit below leaves them
// unconstrained there.
inline constexpr int ev_col_dt_rem = 21;  // step remainder at EPISODE START
inline constexpr int ev_col_dt_exit = 22; // inflated cell-exit bound
inline constexpr int ev_col_dt_s = 23;    // sampled scattering time
inline constexpr int ev_col_dt_a = 24;    // sampled absorption time
inline constexpr int event_row_width = 25;

// The value of an undrawn uniform slot. Outside [0, 1), so it can never be
// mistaken for a draw.
inline constexpr double event_undrawn = -1.0;

// A logged time that never fires. interaction_time returns +inf for a zero
// opacity and dt_to_cell_exit_faces for an all-zero velocity; the log stores
// this finite value instead. Real times are >= 0 (or -0.0), and the value is
// deliberately not event_undrawn. The encode is a single comparison, so it
// has no NaN-producing path.
inline constexpr double event_dt_never = -2.0;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr double
event_time_encode(const double dt) noexcept {
  return dt > std::numeric_limits<double>::max() ? event_dt_never : dt;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr double
event_time_decode(const double v) noexcept {
  return v == event_dt_never ? std::numeric_limits<double>::infinity() : v;
}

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
// scattering episode and u4 the fifth draw of a diffusion episode; pass
// event_undrawn for a slot that was not drawn. p_dir is the post-episode
// lower momentum and pt the p^t it is paired with. dt_rem, dt_exit, dt_s and
// dt_a are passed as computed (+inf included): the encode is applied here,
// so no writer does it by hand.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr EventRow
make_event_row(const std::uint64_t q, const std::uint32_t e, const int kind,
               const double u0, const double u1, const double u2,
               const double u3, const double u4, const int species,
               const double w, const double nu_MeV, const double dt_event,
               const double x[3], const double p_dir[3], const double pt,
               const double res_nu, const double res_null, const double dt_rem,
               const double dt_exit, const double dt_s,
               const double dt_a) noexcept {
  EventRow r{};
  r.v[ev_col_q] = double(q);
  r.v[ev_col_e] = double(e);
  r.v[ev_col_kind] = double(kind);
  r.v[ev_col_ndraw] = kind == event_kind_scatter     ? 4.0
                      : kind == event_kind_diffusion ? 5.0
                                                     : 2.0;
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
  r.v[ev_col_u4] = u4;
  r.v[ev_col_dt_rem] = event_time_encode(dt_rem);
  r.v[ev_col_dt_exit] = event_time_encode(dt_exit);
  r.v[ev_col_dt_s] = event_time_encode(dt_s);
  r.v[ev_col_dt_a] = event_time_encode(dt_a);
  return r;
}

// Per-row audit against the [MCNX-INT-06] and [MCNX-TRP-07] draw maps.
// Returns 0 for a conforming row, otherwise the code of the first violated
// rule. The codes are append-only. No rule here reads the four kinematic
// columns: recomputing the competition from them is a separate audit.
inline constexpr int event_row_ok = 0;
inline constexpr int event_row_bad_key = 1;      // q or e not a valid key
inline constexpr int event_row_bad_kind = 2;     // unknown kind code
inline constexpr int event_row_bad_ndraw = 3;    // not 4 / 5 / 2 for the kind
inline constexpr int event_row_bad_channel = 4;  // u0/u1 != u(S,q,e,0/1)
inline constexpr int event_row_bad_direction = 5; // u2/u3 != u(S,q,e,2/3)
inline constexpr int event_row_extra_draw = 6;   // undrawn slot holds a draw
inline constexpr int event_row_bad_residual = 7; // above the 1e-14 bound
inline constexpr int event_row_bad_diffusion = 8; // u0..u4 != u(S,q,e,0..4)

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
      kd != double(event_kind_step_end) && kd != double(event_kind_escape) &&
      kd != double(event_kind_diffusion))
    return event_row_bad_kind;
  const bool scatter = kd == double(event_kind_scatter);
  const bool diffusion = kd == double(event_kind_diffusion);

  if (r.v[ev_col_ndraw] != (scatter ? 4.0 : diffusion ? 5.0 : 2.0))
    return event_row_bad_ndraw;

  // The kind decides which draw map the uniform slots are held against.
  if (diffusion) {
    // diffusion_uniforms owns the counter step and takes it as an int: it
    // increments its argument and draws at the new value, so it is handed
    // e - 1. Its payload slots (kinematic and residual columns) are not
    // constrained here.
    if (!(ed <= 2147483647.0))
      return event_row_bad_key;
    int c = int(e) - 1;
    const DiffusionUniforms du = diffusion_uniforms(S, q, c);
    if (r.v[ev_col_u0] != du.P || r.v[ev_col_u1] != du.u1 ||
        r.v[ev_col_u2] != du.u2 || r.v[ev_col_u3] != du.r ||
        r.v[ev_col_u4] != du.u_phi)
      return event_row_bad_diffusion;
    return event_row_ok;
  }

  // k = 0, 1: consumed at every episode start, in this order.
  const EpisodeUniforms eu = episode_uniforms(S, q, e);
  if (r.v[ev_col_u0] != eu.u_s || r.v[ev_col_u1] != eu.u_a)
    return event_row_bad_channel;

  // k = 4 belongs to the diffusion episode only.
  if (r.v[ev_col_u4] != event_undrawn)
    return event_row_extra_draw;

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

// Segment length of every fixture row.
inline constexpr double evt_dt = 0.0625;

// Competition inputs under which compete_episode returns the row's kind
// with dt_event == evt_dt. An escape row is the post-segment domain exit
// overriding whatever the competition returned; its fixture is a cell exit.
struct EvtKinematics {
  double dt_rem, dt_exit, dt_s, dt_a;
};

constexpr EvtKinematics evt_kinematics(const int kind) {
  if (kind == event_kind_scatter)
    return {0.5, 0.25, evt_dt, 0.125};
  if (kind == event_kind_absorb)
    return {0.5, 0.25, 0.125, evt_dt};
  if (kind == event_kind_step_end)
    return {evt_dt, 0.5, 0.125, 0.25};
  return {0.5, evt_dt, 0.125, 0.25}; // cell exit, escape
}

// The row kind compete_episode's outcome corresponds to.
constexpr int evt_kind_of(const EpisodeEnd end) {
  return end == EpisodeEnd::Scatter    ? event_kind_scatter
         : end == EpisodeEnd::Absorb   ? event_kind_absorb
         : end == EpisodeEnd::CellExit ? event_kind_cell_exit
                                       : event_kind_step_end;
}

// Re-run the competition from a discrete row's own columns: the logged dt
// is the competition's dt_event bitwise, and the kind is the competition's
// (an escape row may hold any outcome).
constexpr bool evt_recomputes(const EventRow &r) {
  const EpisodeOutcome o = compete_episode(
      event_time_decode(r.v[ev_col_dt_s]), event_time_decode(r.v[ev_col_dt_a]),
      event_time_decode(r.v[ev_col_dt_exit]),
      event_time_decode(r.v[ev_col_dt_rem]));
  return o.dt_event == r.v[ev_col_dt] &&
         (r.v[ev_col_kind] == double(event_kind_escape) ||
          r.v[ev_col_kind] == double(evt_kind_of(o.kind)));
}

constexpr EventRow evt_row_at(const int kind, const std::uint32_t e_key,
                              const bool with_direction, const double res,
                              const EvtKinematics k) {
  const EpisodeUniforms eu = episode_uniforms(evt_S, evt_q, e_key);
  const ScatterUniforms su = scatter_uniforms(evt_S, evt_q, e_key);
  const double x[3] = {0.125, -0.25, 0.5};
  const double p[3] = {0.0, 0.6, 0.8};
  return make_event_row(evt_q, evt_e, kind, eu.u_s, eu.u_a,
                        with_direction ? su.u1 : event_undrawn,
                        with_direction ? su.u2 : event_undrawn, event_undrawn,
                        0, 1.25, 10.0, evt_dt, x, p, 1.0, res, res, k.dt_rem,
                        k.dt_exit, k.dt_s, k.dt_a);
}

constexpr EventRow evt_row(const int kind, const std::uint32_t e_key,
                           const bool with_direction, const double res) {
  return evt_row_at(kind, e_key, with_direction, res, evt_kinematics(kind));
}

// A diffusion row keyed (evt_q, evt_e) whose five uniforms were drawn at
// e_key. The payload slots hold arbitrary finite values.
constexpr EventRow evt_diffusion_row(const std::uint32_t e_key) {
  int c = int(e_key) - 1;
  const DiffusionUniforms du = diffusion_uniforms(evt_S, evt_q, c);
  const double x[3] = {0.125, -0.25, 0.5};
  const double p[3] = {0.0, 0.6, 0.8};
  return make_event_row(evt_q, evt_e, event_kind_diffusion, du.P, du.u1, du.u2,
                        du.r, du.u_phi, 0, 1.25, 10.0, evt_dt, x, p, 1.0, 0.25,
                        0.75, 0.5, 0.125, 0.375, 1.0);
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
inline constexpr EventRow evt_good_diffusion = evt_diffusion_row(evt_e);

// Zero opacity in both channels: neither time ever fires.
inline constexpr double evt_inf = std::numeric_limits<double>::infinity();
inline constexpr EventRow evt_transparent_cell =
    evt_row_at(event_kind_cell_exit, evt_e, false, 0.0,
               {0.5, evt_dt, evt_inf, evt_inf});
inline constexpr EventRow evt_transparent_step =
    evt_row_at(event_kind_step_end, evt_e, false, 0.0,
               {evt_dt, 0.5, evt_inf, evt_inf});

} // namespace detail

static_assert(event_row_width == 25 && ev_col_res_null == 19 &&
                  ev_col_u4 == 20 && ev_col_dt_rem == 21 &&
                  ev_col_dt_exit == 22 && ev_col_dt_s == 23 &&
                  ev_col_dt_a == 24,
              "the five widening columns are appended after the original 20, "
              "which keep their positions");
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

// The fifth uniform slot and the diffusion row kind ([MCNX-TRP-07]).
static_assert(event_row_violation(detail::evt_S, detail::evt_good_diffusion) ==
                      event_row_ok &&
                  detail::evt_good_diffusion.v[ev_col_ndraw] == 5.0 &&
                  detail::evt_good_diffusion.v[ev_col_kind] ==
                      double(event_kind_diffusion),
              "[MCNX-TRP-07] a diffusion episode consumes k = 0..4 at one e");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_swapped(detail::evt_good_diffusion,
                                          ev_col_u1, ev_col_u2)) ==
                      event_row_bad_diffusion &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_swapped(detail::evt_good_diffusion,
                                          ev_col_u3, ev_col_u4)) ==
                      event_row_bad_diffusion &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_diffusion, ev_col_u4,
                                       event_undrawn)) ==
                      event_row_bad_diffusion,
              "[MCNX-TRP-07] the audit rejects swapped or missing diffusion "
              "draws");
static_assert(event_row_violation(detail::evt_S,
                                  detail::evt_diffusion_row(detail::evt_e +
                                                            1)) ==
                      event_row_bad_diffusion &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_diffusion, ev_col_e,
                                       double(detail::evt_e + 1))) ==
                      event_row_bad_diffusion,
              "[MCNX-TRP-07] the audit rejects diffusion draws taken at a "
              "wrong e");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_diffusion,
                                       ev_col_ndraw, 4.0)) ==
                      event_row_bad_ndraw &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_scatter, ev_col_ndraw,
                                       5.0)) == event_row_bad_ndraw &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_ndraw,
                                       5.0)) == event_row_bad_ndraw,
              "the audit rejects a draw count that is not the kind's: 4 "
              "scattering, 5 diffusion, 2 otherwise");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_u4,
                                       0.5)) == event_row_extra_draw &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_scatter, ev_col_u4,
                                       0.5)) == event_row_extra_draw &&
                  detail::evt_good_cell.v[ev_col_u4] == event_undrawn &&
                  detail::evt_good_scatter.v[ev_col_u4] == event_undrawn,
              "[MCNX-INT-06] the audit rejects a fifth draw on a discrete "
              "episode");
static_assert(event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_diffusion, ev_col_e,
                                       2147483648.0)) == event_row_bad_key &&
                  event_row_violation(
                      detail::evt_S,
                      detail::evt_with(detail::evt_good_cell, ev_col_kind,
                                       7.0)) == event_row_bad_kind,
              "the audit rejects a diffusion e beyond the int counter and a "
              "kind code past the diffusion kind");

// The kinematic columns: each discrete row carries what its competition
// needs, and the never-fires sentinel keeps the log finite.
static_assert(
    detail::evt_recomputes(detail::evt_good_scatter) &&
        detail::evt_recomputes(detail::evt_good_cell) &&
        detail::evt_recomputes(
            detail::evt_row(event_kind_absorb, detail::evt_e, false, 0.0)) &&
        detail::evt_recomputes(
            detail::evt_row(event_kind_step_end, detail::evt_e, false, 0.0)) &&
        detail::evt_recomputes(
            detail::evt_row(event_kind_escape, detail::evt_e, false, 0.0)),
    "[MCNX-INT-02] compete_episode on a discrete row's logged dt_s, dt_a, "
    "dt_exit, dt_rem returns the row's kind and its dt bitwise");
static_assert(
    !detail::evt_recomputes(detail::evt_with(detail::evt_good_scatter,
                                             ev_col_dt_a, 0.03125)) &&
        !detail::evt_recomputes(detail::evt_with(detail::evt_good_cell,
                                                 ev_col_dt_rem, 0.03125)) &&
        !detail::evt_recomputes(detail::evt_swapped(detail::evt_good_scatter,
                                                    ev_col_dt_s,
                                                    ev_col_dt_exit)),
    "the recomputation tells a row whose kinematic columns do not give its "
    "outcome");
static_assert(event_time_encode(0.0) == 0.0 && event_time_encode(0.0625) ==
                                                   0.0625 &&
                  event_time_decode(event_time_encode(0.0625)) == 0.0625 &&
                  event_time_decode(event_time_encode(0.0)) == 0.0 &&
                  event_time_encode(std::numeric_limits<double>::max()) ==
                      std::numeric_limits<double>::max() &&
                  event_time_encode(detail::evt_inf) == event_dt_never &&
                  event_time_decode(event_dt_never) == detail::evt_inf &&
                  event_dt_never != event_undrawn && event_dt_never < 0.0,
              "a finite time is logged unchanged; +inf is logged as the "
              "finite never-fires sentinel and decodes back to +inf");
static_assert(detail::evt_transparent_cell.v[ev_col_dt_s] == event_dt_never &&
                  detail::evt_transparent_cell.v[ev_col_dt_a] ==
                      event_dt_never &&
                  detail::evt_transparent_cell.v[ev_col_dt_exit] ==
                      detail::evt_dt &&
                  detail::evt_recomputes(detail::evt_transparent_cell) &&
                  detail::evt_recomputes(detail::evt_transparent_step) &&
                  event_row_violation(detail::evt_S,
                                      detail::evt_transparent_cell) ==
                      event_row_ok &&
                  event_row_violation(detail::evt_S,
                                      detail::evt_transparent_step) ==
                      event_row_ok,
              "a zero-opacity episode logs both channel times as the "
              "sentinel, and its decoded row still gives cell exit / step end");

} // namespace MCNuX

#endif // MCNUX_EVENTLOG_HXX
