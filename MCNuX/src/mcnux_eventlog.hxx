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
// OUTSIDE the three wrapper call sites of EpisodeAdvance (episode_uniforms,
// scatter_uniforms, diffusion_uniforms) would not appear in any row; that
// stays an inspection item.
//
// The row has five uniform slots (k = 0..4). A discrete episode fills two
// (four if it ends in scattering); the diffusion episode of [MCNX-TRP-07]
// fills all five and has its own row kind (event_kind_diffusion), appended by
// EpisodeAdvance where the criterion of [MCNX-TRP-06] holds after a performed
// scattering. A diffusion row is NOT a sampling episode: it has no
// competition, so its four competition slots carry the episode's own payload
// (the two leg durations of [MCNX-TRP-09], f_free of [MCNX-TRP-08] or the
// atom sentinel, cos theta_2 of [MCNX-TRP-10]), its dt column is the whole
// step remainder it consumed, and its residual columns are the elasticity and
// null residuals of the redrawn outgoing momentum. It is appended on every
// path of the episode, including one whose legs left the domain (no separate
// escape row follows it).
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
// The episode kinematics / competition audit ([MCNX-INT-01], [MCNX-INT-02];
// specs/verification-suite-design.md, `interactions-fixedseed`). Three rule
// sets, all constexpr here and applied to every row by MCNuX_EventLog:
//  * per row (event_row_violation, code 9): compete_episode on the row's own
//    logged dt_s, dt_a, dt_exit, dt_rem returns the logged kind and the
//    logged dt bitwise (exact tier). This holds for eventless rows too, and
//    covers the tie -> scatter rule and the zero-opacity channels. An escape
//    row may hold any winner (the domain exit overrides it) but its dt is
//    still the competition's. Diffusion rows are skipped: their four slots
//    are payload, held against the diffusion rules instead (causal cap, leg
//    split, atom identity, angle range; codes 10..13).
//  * per cell-exit row (event_face_check): the post-episode position lies on
//    a cell face of the level grid, on at least one axis, within the
//    documented exit inflation cell_exit_inflate plus a few ulps of the
//    domain scale.
//  * per packet (event_sequence_violation): besides the draw-map sequence
//    rules, a packet's step ends with a step-end, absorb, escape or
//    diffusion row, OR the packet logs no later row. A diffusion row ends the
//    step ([MCNX-TRP-06]: at most one diffusion episode per (packet, step),
//    no sampling episode after it), directly follows a scatter row of the
//    same step, and consumes exactly the remainder that scatter left.
// Scope limits of that audit, by construction:
//  (a) The face rule assumes the frozen episode-start coordinate velocity is
//      exact over the segment, i.e. a metric constant along it: dt_exit is
//      computed from the frozen dx^i/dt while the push is RK4 on the gathered
//      metric. Every event-log benchmark is Cartesian Minkowski. A
//      curved-metric run with the log on would abort at this rule; that is a
//      restriction of the log, not a defect of the transport.
//  (b) dt_s, dt_a, dt_exit and dt_rem are taken AS LOGGED. No opacity and no
//      p^t is logged, so the [MCNX-INT-01] draw law -ln(1 - u) p^t/(kappa nu)
//      is not recomputed here (selftest rows 106..113 and `stats-beam` hold
//      it), and a zero opacity is checked only as "the sentinel decodes to
//      +inf and that channel never wins".
//  (c) A cell-exit row with dt = 0 (a signed zero, the half-open boundary
//      convention of dt_to_cell_exit) is legal.
//  (d) A missing terminator is detectable only when the packet logs a later
//      row: the row-less exits above leave a non-terminal last row by design.
//
// Free of cctk.h and CarpetX includes.

#include "mcnux_diffusion_legs.hxx" // diffusion_time_split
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
// these four slots are the episode's own payload (the ev_col_dif_* aliases
// below), written through make_diffusion_row.
inline constexpr int ev_col_dt_rem = 21;  // step remainder at EPISODE START
inline constexpr int ev_col_dt_exit = 22; // inflated cell-exit bound
inline constexpr int ev_col_dt_s = 23;    // sampled scattering time
inline constexpr int ev_col_dt_a = 24;    // sampled absorption time
inline constexpr int event_row_width = 25;

// The same four slots on a diffusion row (no new column: the row stays 25
// wide). Its ev_col_dt is the coordinate step remainder Dt_rem the episode
// consumed, ev_col_x.. the position after the two legs, ev_col_dx.. the
// redrawn outgoing p_i / p^t, and the residual columns those of that
// momentum.
inline constexpr int ev_col_dif_t_adv = ev_col_dt_rem;   // advection leg
inline constexpr int ev_col_dif_t_free = ev_col_dt_exit; // free-streaming leg
// f_free = r_d / Dt'_rem in [0, 1] on the continuous branch, or
// event_diffusion_atom on the no-scatter atom
inline constexpr int ev_col_dif_f_free = ev_col_dt_s;
inline constexpr int ev_col_dif_cos_theta2 = ev_col_dt_a; // n_out . n_f

// The value of an undrawn uniform slot. Outside [0, 1), so it can never be
// mistaken for a draw.
inline constexpr double event_undrawn = -1.0;

// A logged time that never fires. interaction_time returns +inf for a zero
// opacity and dt_to_cell_exit_faces for an all-zero velocity; the log stores
// this finite value instead. Real times are >= 0 (or -0.0), and the value is
// deliberately not event_undrawn. The encode is a single comparison, so it
// has no NaN-producing path.
inline constexpr double event_dt_never = -2.0;

// The f_free slot of a diffusion row that took the no-scatter atom of
// [MCNX-TRP-08] (where f_free is 1 by rule). The continuous branch can also
// return f_free == 1 through its clamp, so the atom is a value of its own:
// negative, hence never an f_free, and neither event_undrawn nor
// event_dt_never.
inline constexpr double event_diffusion_atom = -3.0;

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

// Build the row of a diffusion episode ([MCNX-TRP-06], [MCNX-TRP-07]). The
// five uniforms are those diffusion_uniforms returned at e, in k order;
// dt_rem is the coordinate remainder the episode consumed; x the position
// after the legs; p_dir and pt the redrawn outgoing momentum; t_adv and
// t_free the two leg durations; f_free and atom those of
// diffusion_displacement; cos_theta2 that of diffusion_momentum_exchange.
// Every value is finite by construction, so the encode of make_event_row
// passes each through unchanged.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr EventRow
make_diffusion_row(const std::uint64_t q, const std::uint32_t e,
                   const double P, const double u1, const double u2,
                   const double r, const double u_phi, const int species,
                   const double w, const double nu_MeV, const double dt_rem,
                   const double x[3], const double p_dir[3], const double pt,
                   const double res_nu, const double res_null,
                   const double t_adv, const double t_free,
                   const double f_free, const bool atom,
                   const double cos_theta2) noexcept {
  return make_event_row(q, e, event_kind_diffusion, P, u1, u2, r, u_phi,
                        species, w, nu_MeV, dt_rem, x, p_dir, pt, res_nu,
                        res_null, t_adv, t_free,
                        atom ? event_diffusion_atom : f_free, cos_theta2);
}

// The row kind compete_episode's outcome corresponds to.
constexpr int event_kind_of(const EpisodeEnd end) noexcept {
  return end == EpisodeEnd::Scatter    ? event_kind_scatter
         : end == EpisodeEnd::Absorb   ? event_kind_absorb
         : end == EpisodeEnd::CellExit ? event_kind_cell_exit
                                       : event_kind_step_end;
}

// Re-run the [MCNX-INT-02] competition from a discrete row's own columns:
// the logged dt is the competition's dt_event bitwise, and the kind is the
// competition's (an escape row may hold any outcome: the post-segment domain
// exit overrides it). The one competition is compete_episode itself, so the
// min rule, the strict-precedence rule and tie -> scatter are the kernel's.
// A non-finite column fails the dt comparison.
constexpr bool event_row_recomputes(const EventRow &r) noexcept {
  const EpisodeOutcome o = compete_episode(
      event_time_decode(r.v[ev_col_dt_s]), event_time_decode(r.v[ev_col_dt_a]),
      event_time_decode(r.v[ev_col_dt_exit]),
      event_time_decode(r.v[ev_col_dt_rem]));
  return o.dt_event == r.v[ev_col_dt] &&
         (r.v[ev_col_kind] == double(event_kind_escape) ||
          r.v[ev_col_kind] == double(event_kind_of(o.kind)));
}

// Per-row audit against the [MCNX-INT-06] and [MCNX-TRP-07] draw maps and,
// for a discrete row, the [MCNX-INT-02] competition recomputed from its four
// kinematic columns. Returns 0 for a conforming row, otherwise the code of
// the first violated rule. The codes are append-only, and the competition
// rule is tested last, so codes 1..8 keep precedence. A diffusion row is
// held against codes 1..3, 8, 7 and then 10..13, in that order.
inline constexpr int event_row_ok = 0;
inline constexpr int event_row_bad_key = 1;      // q or e not a valid key
inline constexpr int event_row_bad_kind = 2;     // unknown kind code
inline constexpr int event_row_bad_ndraw = 3;    // not 4 / 5 / 2 for the kind
inline constexpr int event_row_bad_channel = 4;  // u0/u1 != u(S,q,e,0/1)
inline constexpr int event_row_bad_direction = 5; // u2/u3 != u(S,q,e,2/3)
inline constexpr int event_row_extra_draw = 6;   // undrawn slot holds a draw
inline constexpr int event_row_bad_residual = 7; // above the 1e-14 bound
inline constexpr int event_row_bad_diffusion = 8; // u0..u4 != u(S,q,e,0..4)
// kind or dt is not compete_episode(dt_s, dt_a, dt_exit, dt_rem) as logged
inline constexpr int event_row_bad_competition = 9;
// Diffusion rows only. [MCNX-TRP-08] causal cap: r_d = f_free Dt'_rem, so
// r_d <= Dt'_rem is f_free in [0, 1] (or the atom, where r_d = Dt'_rem).
inline constexpr int event_row_bad_diffusion_cap = 10;
// [MCNX-TRP-10] atom identity: cos theta_2 = 1 exactly, no advection leg.
inline constexpr int event_row_bad_diffusion_atom = 11;
// [MCNX-TRP-09]: the remainder is positive, both legs are >= 0, sum to it
// bitwise and are diffusion_time_split(f_free, atom, dt) bitwise.
inline constexpr int event_row_bad_diffusion_legs = 12;
// cos theta_2 outside [-1, 1].
inline constexpr int event_row_bad_diffusion_angle = 13;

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
    // e - 1.
    if (!(ed <= 2147483647.0))
      return event_row_bad_key;
    int c = int(e) - 1;
    const DiffusionUniforms du = diffusion_uniforms(S, q, c);
    if (r.v[ev_col_u0] != du.P || r.v[ev_col_u1] != du.u1 ||
        r.v[ev_col_u2] != du.u2 || r.v[ev_col_u3] != du.r ||
        r.v[ev_col_u4] != du.u_phi)
      return event_row_bad_diffusion;
    // The redrawn outgoing momentum is elastic and null against the pinned
    // scattering-cell kinematics, to the bound of a discrete scattering.
    if (!(r.v[ev_col_res_nu] >= 0.0) ||
        !(r.v[ev_col_res_nu] <= event_residual_bound) ||
        !(r.v[ev_col_res_null] >= 0.0) ||
        !(r.v[ev_col_res_null] <= event_residual_bound))
      return event_row_bad_residual;
    // Causal cap.
    const double fd = r.v[ev_col_dif_f_free];
    const bool atom = fd == event_diffusion_atom;
    if (!atom && (!(fd >= 0.0) || !(fd <= 1.0)))
      return event_row_bad_diffusion_cap;
    // Atom identity.
    const double t_adv = r.v[ev_col_dif_t_adv];
    const double t_free = r.v[ev_col_dif_t_free];
    const double ct = r.v[ev_col_dif_cos_theta2];
    if (atom && (ct != 1.0 || t_adv != 0.0))
      return event_row_bad_diffusion_atom;
    // The two legs: the one split of the kernel, recomputed from the row.
    const double dt = r.v[ev_col_dt];
    if (!(dt > 0.0) || !(dt <= std::numeric_limits<double>::max()) ||
        !(t_adv >= 0.0) || !(t_free >= 0.0) || t_adv + t_free != dt)
      return event_row_bad_diffusion_legs;
    const DiffusionTimeSplit split =
        diffusion_time_split(atom ? 1.0 : fd, atom, dt);
    if (t_adv != split.t_adv || t_free != split.t_free)
      return event_row_bad_diffusion_legs;
    if (!(ct >= -1.0) || !(ct <= 1.0))
      return event_row_bad_diffusion_angle;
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

  // The outcome and the segment length are the competition's.
  if (!event_row_recomputes(r))
    return event_row_bad_competition;
  return event_row_ok;
}

// ---------------------------------------------------------------------------
// Cell-face rule of a cell-exit row
// ---------------------------------------------------------------------------
// A cell-exit episode advances the packet by the inflated exit time, so its
// post-episode position sits on the face it crossed, on the far side by at
// most (cell_exit_inflate - 1) of the distance travelled (<= one cell width
// along that axis), plus the roundoff of the push. The roundoff scales with
// the coordinate magnitude, not with the cell, so the bound is absolute and
// two-sided per axis:
//     (cell_exit_inflate - 1) dx_d
//         + event_face_roundoff_ulps eps max(|prob_lo_d|, |prob_hi_d|, dx_d).
// It is NOT relative to the coordinate: a row on the face x_d = 0 holds a
// coordinate of order 1e-17.
inline constexpr double event_face_roundoff_ulps = 8.0;

constexpr double event_face_bound(const double prob_lo, const double prob_hi,
                                  const double dx) noexcept {
  const double alo = prob_lo < 0.0 ? -prob_lo : prob_lo;
  const double ahi = prob_hi < 0.0 ? -prob_hi : prob_hi;
  double scale = alo > ahi ? alo : ahi;
  if (dx > scale)
    scale = dx;
  return (cell_exit_inflate - 1.0) * dx +
         event_face_roundoff_ulps * std::numeric_limits<double>::epsilon() *
             scale;
}

// Distance from x to the nearest face plane prob_lo + n dx along one axis.
// The plane is formed as the kernel forms its faces (prob_lo + ic * dx,
// mcnux_advance.hxx), so a position bitwise on a face gives 0. A position
// with no representable face index (or a non-finite one) gives the largest
// double, which no bound admits.
constexpr double event_face_residual(const double x, const double prob_lo,
                                     const double dx) noexcept {
  const double r = (x - prob_lo) / dx;
  if (!(r > -4503599627370496.0 && r < 4503599627370496.0))
    return std::numeric_limits<double>::max();
  const long long n = static_cast<long long>(r >= 0.0 ? r + 0.5 : r - 0.5);
  const double off = x - (prob_lo + double(n) * dx);
  return off < 0.0 ? -off : off;
}

// The axis on which the position is closest to a face, measured in units of
// that axis's bound.
struct EventFaceCheck {
  double residual; // |x_d - face| on that axis
  double bound;    // event_face_bound of that axis
  int axis;
  constexpr bool on_face() const noexcept { return residual <= bound; }
};

constexpr EventFaceCheck event_face_check(const double x[3],
                                          const double prob_lo[3],
                                          const double prob_hi[3],
                                          const double dx[3]) noexcept {
  EventFaceCheck best{event_face_residual(x[0], prob_lo[0], dx[0]),
                      event_face_bound(prob_lo[0], prob_hi[0], dx[0]), 0};
  for (int d = 1; d < 3; ++d) {
    const double res = event_face_residual(x[d], prob_lo[d], dx[d]);
    const double bnd = event_face_bound(prob_lo[d], prob_hi[d], dx[d]);
    // res / bnd < best.residual / best.bound, without the divisions (the
    // bounds are positive and of machine-epsilon size).
    if (res * best.bound < best.residual * bnd)
      best = EventFaceCheck{res, bnd, d};
  }
  return best;
}

constexpr EventFaceCheck event_row_face_check(const EventRow &r,
                                              const double prob_lo[3],
                                              const double prob_hi[3],
                                              const double dx[3]) noexcept {
  const double x[3] = {r.v[ev_col_x], r.v[ev_col_y], r.v[ev_col_z]};
  return event_face_check(x, prob_lo, prob_hi, dx);
}

// ---------------------------------------------------------------------------
// Per-packet sequence rules
// ---------------------------------------------------------------------------
// What the audit remembers about one packet between rows and steps. The
// value-initialized trace (seen == false) is a packet with no row yet.
struct PacketTrace {
  bool seen;
  std::uint32_t last_e;
  double w;
  double species;
  bool removed;      // an absorb or escape row has been seen
  int step_end_iter; // iteration of the last step-end row, or -1
  int prev_kind;     // kind of the previous row
  int prev_iter;     // iteration of the previous row
  // Step remainder the previous row left: its logged dt_rem - dt, the very
  // subtraction the kernel makes (0 after a diffusion row, which consumes
  // the whole remainder).
  double prev_rem;
};

inline constexpr PacketTrace packet_trace_empty{false, 0u, 0.0, 0.0, false,
                                                -1,    0,  -1,  0.0};

// Codes of the first violated sequence rule, append-only. The rules are
// tested in this order.
inline constexpr int event_seq_ok = 0;
inline constexpr int event_seq_first_e = 1;       // first episode is not e = 1
inline constexpr int event_seq_after_removal = 2; // row after absorb / escape
// row after a step-end or diffusion row of the same step
inline constexpr int event_seq_after_step_end = 3;
inline constexpr int event_seq_e_gap = 4;         // e did not advance by 1
inline constexpr int event_seq_changed = 5;       // weight or species changed
// The previous row left the packet mid-step (scatter or cell exit), yet this
// row belongs to a later step: the earlier step never ended. A packet's step
// ends with a step-end, absorb, escape or diffusion row, OR the packet logs
// no later row (the row-less exits remove the packet or are fatal).
inline constexpr int event_seq_no_terminator = 6;
// [MCNX-TRP-06] a diffusion row whose previous row of the same packet is not
// a scatter row of the same step: the diffusion episode is entered only
// after a performed scattering, as the packet's next episode. Also returned
// for a packet whose first row is a diffusion row with e = 1 (a wrong first
// e keeps precedence, code 1).
inline constexpr int event_seq_diffusion_no_scatter = 7;
// [MCNX-TRP-06] the diffusion row's dt is not, bitwise, the remainder its
// scatter row left (logged dt_rem - dt): the episode finishes the step over
// exactly Dt_rem.
inline constexpr int event_seq_diffusion_remainder = 8;

// `row` must already have passed event_row_violation (valid key and kind).
// `iteration` is the transport step the row was logged in.
constexpr int event_sequence_violation(const PacketTrace &t,
                                       const EventRow &row,
                                       const int iteration) noexcept {
  const std::uint32_t e = static_cast<std::uint32_t>(row.v[ev_col_e]);
  // Creation leaves e = 0, so the first episode of any packet is e = 1.
  const bool diffusion = row.v[ev_col_kind] == double(event_kind_diffusion);
  if (!t.seen) {
    if (e != 1u)
      return event_seq_first_e;
    return diffusion ? event_seq_diffusion_no_scatter : event_seq_ok;
  }
  if (t.removed)
    return event_seq_after_removal;
  if (t.step_end_iter == iteration)
    return event_seq_after_step_end;
  if (e != t.last_e + 1u)
    return event_seq_e_gap;
  if (row.v[ev_col_w] != t.w || row.v[ev_col_species] != t.species)
    return event_seq_changed;
  if ((t.prev_kind == event_kind_scatter ||
       t.prev_kind == event_kind_cell_exit) &&
      iteration > t.prev_iter)
    return event_seq_no_terminator;
  if (diffusion) {
    if (t.prev_kind != event_kind_scatter || iteration != t.prev_iter)
      return event_seq_diffusion_no_scatter;
    if (row.v[ev_col_dt] != t.prev_rem)
      return event_seq_diffusion_remainder;
  }
  return event_seq_ok;
}

// The trace after a row that event_sequence_violation accepted.
constexpr PacketTrace event_sequence_advance(PacketTrace t,
                                             const EventRow &row,
                                             const int iteration) noexcept {
  const int kind = static_cast<int>(row.v[ev_col_kind]);
  if (!t.seen) {
    t.seen = true;
    t.w = row.v[ev_col_w];
    t.species = row.v[ev_col_species];
  }
  t.last_e = static_cast<std::uint32_t>(row.v[ev_col_e]);
  if (kind == event_kind_absorb || kind == event_kind_escape)
    t.removed = true;
  // A diffusion episode consumes all remaining step time ([MCNX-TRP-06]): it
  // ends the packet's step exactly as a step-end row does.
  if (kind == event_kind_step_end || kind == event_kind_diffusion)
    t.step_end_iter = iteration;
  t.prev_kind = kind;
  t.prev_iter = iteration;
  t.prev_rem = kind == event_kind_diffusion
                   ? 0.0
                   : event_time_decode(row.v[ev_col_dt_rem]) - row.v[ev_col_dt];
  return t;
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
// scatter rows = slot 10, absorb rows = slot 13, diffusion rows = slot 16;
// layout in mcnux_advance.hxx).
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

// The remainder the scatter fixture leaves (its dt_rem 0.5 less its segment):
// the dt of every diffusion fixture row, so that a diffusion row can follow
// the scatter fixture in a sequence.
inline constexpr double evt_dif_dt = 0.5 - evt_dt;

// A conforming diffusion row keyed (evt_q, evt_e) whose five uniforms were
// drawn at e_key, over the remainder dt with the given branch, f_free and
// cos theta_2; the legs are the kernel's split.
constexpr EventRow evt_diffusion_row_at(const std::uint32_t e_key,
                                        const double dt, const double f_free,
                                        const bool atom,
                                        const double cos_theta2) {
  int c = int(e_key) - 1;
  const DiffusionUniforms du = diffusion_uniforms(evt_S, evt_q, c);
  const double x[3] = {0.125, -0.25, 0.5};
  const double p[3] = {0.0, 0.6, 0.8};
  const DiffusionTimeSplit sp = diffusion_time_split(f_free, atom, dt);
  return make_diffusion_row(evt_q, evt_e, du.P, du.u1, du.u2, du.r, du.u_phi,
                            0, 1.25, 10.0, dt, x, p, 1.0, 2.0e-16, 2.0e-16,
                            sp.t_adv, sp.t_free, f_free, atom, cos_theta2);
}

// The continuous-branch fixture: f_free = 0.25, cos theta_2 = 0.5.
constexpr EventRow evt_diffusion_row(const std::uint32_t e_key) {
  return evt_diffusion_row_at(e_key, evt_dif_dt, 0.25, false, 0.5);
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
// The no-scatter atom: f_free = 1 by rule, cos theta_2 = 1, no advection.
inline constexpr EventRow evt_good_atom =
    evt_diffusion_row_at(evt_e, evt_dif_dt, 1.0, true, 1.0);

// Zero opacity in both channels: neither time ever fires.
inline constexpr double evt_inf = std::numeric_limits<double>::infinity();
inline constexpr EventRow evt_transparent_cell =
    evt_row_at(event_kind_cell_exit, evt_e, false, 0.0,
               {0.5, evt_dt, evt_inf, evt_inf});
inline constexpr EventRow evt_transparent_step =
    evt_row_at(event_kind_step_end, evt_e, false, 0.0,
               {evt_dt, 0.5, evt_inf, evt_inf});

// A sequence-fixture row: kind's conforming row with its e replaced (the
// sequence rules read e, kind, w and species only).
constexpr EventRow evt_seq_row(const int kind, const std::uint32_t e) {
  if (kind == event_kind_diffusion)
    return evt_with(evt_good_diffusion, ev_col_e, double(e));
  const bool sc = kind == event_kind_scatter;
  return evt_with(evt_row(kind, evt_e, sc, sc ? 2.0e-16 : 0.0), ev_col_e,
                  double(e));
}

// Fold the sequence rules over one packet's (row, iteration) pairs, as
// MCNuX_EventLog does: the code of the first rejected row, or event_seq_ok.
struct EvtStep {
  EventRow row;
  int iteration;
};

constexpr int evt_sequence_code(const EvtStep *const steps, const int n) {
  PacketTrace t = packet_trace_empty;
  for (int i = 0; i < n; ++i) {
    const int code =
        event_sequence_violation(t, steps[i].row, steps[i].iteration);
    if (code != event_seq_ok)
      return code;
    t = event_sequence_advance(t, steps[i].row, steps[i].iteration);
  }
  return event_seq_ok;
}

constexpr int evt_seq1(const int k1, const std::uint32_t e1, const int i1) {
  const EvtStep s[1] = {{evt_seq_row(k1, e1), i1}};
  return evt_sequence_code(s, 1);
}

constexpr int evt_seq2(const int k1, const int i1, const int k2,
                       const int i2) {
  const EvtStep s[2] = {{evt_seq_row(k1, 1u), i1}, {evt_seq_row(k2, 2u), i2}};
  return evt_sequence_code(s, 2);
}

constexpr int evt_seq3(const int k1, const int i1, const int k2, const int i2,
                       const int k3, const int i3) {
  const EvtStep s[3] = {{evt_seq_row(k1, 1u), i1},
                        {evt_seq_row(k2, 2u), i2},
                        {evt_seq_row(k3, 3u), i3}};
  return evt_sequence_code(s, 3);
}

// Two rows of one packet in consecutive steps, the second one altered.
constexpr int evt_seq2_altered(const std::uint32_t e2, const int col,
                               const double value) {
  const EvtStep s[2] = {
      {evt_seq_row(event_kind_step_end, 1u), 1},
      {evt_with(evt_seq_row(event_kind_cell_exit, e2), col, value), 2}};
  return evt_sequence_code(s, 2);
}

// A scatter row and then, in the same step, the diffusion fixture altered in
// one column (the sequence rules do not re-run the per-row audit).
constexpr int evt_seq2_dif_altered(const int col, const double value) {
  const EvtStep s[2] = {
      {evt_seq_row(event_kind_scatter, 1u), 1},
      {evt_with(evt_seq_row(event_kind_diffusion, 2u), col, value), 1}};
  return evt_sequence_code(s, 2);
}

// Face-rule geometry: the domain [-1, 1]^3 in cells of 0.25 (binary-exact
// faces), and the face check of one position in it.
constexpr EventFaceCheck evt_face(const double x, const double y,
                                  const double z) {
  const double lo[3] = {-1.0, -1.0, -1.0};
  const double hi[3] = {1.0, 1.0, 1.0};
  const double dx[3] = {0.25, 0.25, 0.25};
  const double pos[3] = {x, y, z};
  return event_face_check(pos, lo, hi, dx);
}

// The face check of a row's position columns in the same geometry.
constexpr EventFaceCheck evt_row_face(const EventRow &r) {
  const double lo[3] = {-1.0, -1.0, -1.0};
  const double hi[3] = {1.0, 1.0, 1.0};
  const double dx[3] = {0.25, 0.25, 0.25};
  return event_row_face_check(r, lo, hi, dx);
}

// One ulp of a double just below 0.25, and of one just above it.
inline constexpr double evt_ulp_below_quarter = 0x1p-55;
inline constexpr double evt_ulp_above_quarter = 0x1p-54;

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
    event_row_recomputes(detail::evt_good_scatter) &&
        event_row_recomputes(detail::evt_good_cell) &&
        event_row_recomputes(
            detail::evt_row(event_kind_absorb, detail::evt_e, false, 0.0)) &&
        event_row_recomputes(
            detail::evt_row(event_kind_step_end, detail::evt_e, false, 0.0)) &&
        event_row_recomputes(
            detail::evt_row(event_kind_escape, detail::evt_e, false, 0.0)),
    "[MCNX-INT-02] compete_episode on a discrete row's logged dt_s, dt_a, "
    "dt_exit, dt_rem returns the row's kind and its dt bitwise");
static_assert(
    !event_row_recomputes(detail::evt_with(detail::evt_good_scatter,
                                             ev_col_dt_a, 0.03125)) &&
        !event_row_recomputes(detail::evt_with(detail::evt_good_cell,
                                                 ev_col_dt_rem, 0.03125)) &&
        !event_row_recomputes(detail::evt_swapped(detail::evt_good_scatter,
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
                  event_row_recomputes(detail::evt_transparent_cell) &&
                  event_row_recomputes(detail::evt_transparent_step) &&
                  event_row_violation(detail::evt_S,
                                      detail::evt_transparent_cell) ==
                      event_row_ok &&
                  event_row_violation(detail::evt_S,
                                      detail::evt_transparent_step) ==
                      event_row_ok,
              "a zero-opacity episode logs both channel times as the "
              "sentinel, and its decoded row still gives cell exit / step end");

// ---------------------------------------------------------------------------
// The episode kinematics / competition audit: planted violations.
// ---------------------------------------------------------------------------

// Wrong winner, through the per-row audit itself (code 9).
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_cell, ev_col_kind,
                                         double(event_kind_step_end))) ==
            event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(
                detail::evt_row(event_kind_step_end, detail::evt_e, false,
                                0.0),
                ev_col_kind, double(event_kind_cell_exit))) ==
            event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(
                detail::evt_row(event_kind_absorb, detail::evt_e, false, 0.0),
                ev_col_kind, double(event_kind_cell_exit))) ==
            event_row_bad_competition,
    "[MCNX-INT-02] the audit rejects an eventless row whose logged outcome "
    "is not the one its own dt_exit / dt_rem give, and an absorption logged "
    "as a cell exit");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_scatter,
                                         ev_col_dt_a, 0.03125)) ==
            event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_swapped(detail::evt_good_scatter, ev_col_dt_s,
                                ev_col_dt_exit)) == event_row_bad_competition,
    "[MCNX-INT-02] the audit rejects a scattering row whose absorption time "
    "was the shorter, or whose cell exit preceded the scattering");
static_assert(
    event_row_violation(
        detail::evt_S,
        detail::evt_row_at(event_kind_scatter, detail::evt_e, true, 2.0e-16,
                           {0.5, 0.25, detail::evt_dt, detail::evt_dt})) ==
            event_row_ok &&
        event_row_violation(
            detail::evt_S,
            detail::evt_row_at(event_kind_absorb, detail::evt_e, false, 0.0,
                               {0.5, 0.25, detail::evt_dt, detail::evt_dt})) ==
            event_row_bad_competition,
    "[MCNX-INT-02] a bitwise dt_s == dt_a tie is a scattering: the audit "
    "accepts it logged as scatter and rejects it logged as absorb");
static_assert(
    event_row_violation(
        detail::evt_S,
        detail::evt_row_at(event_kind_absorb, detail::evt_e, false, 0.0,
                           {0.5, detail::evt_dt, detail::evt_inf,
                            detail::evt_inf})) == event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_row_at(event_kind_absorb, detail::evt_e, false, 0.0,
                               {0.5, 0.25, detail::evt_dt,
                                detail::evt_inf})) ==
            event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_row_at(event_kind_scatter, detail::evt_e, true,
                               2.0e-16,
                               {0.5, 0.25, detail::evt_dt,
                                detail::evt_inf})) == event_row_ok,
    "[MCNX-INT-01]/[MCNX-INT-02] a zero-opacity channel never wins: with "
    "both sentinels the row cannot be an absorption, and with a transparent "
    "absorption channel only scattering can fire");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_cell, ev_col_dt,
                                         0.125)) ==
            event_row_bad_competition &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_scatter,
                                             ev_col_dt, 0.03125)) ==
            event_row_bad_competition &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_cell,
                                             ev_col_dt_rem, 0.03125)) ==
            event_row_bad_competition,
    "[MCNX-INT-02] the audit rejects a segment length that is not the "
    "recomputed dt_event bitwise");
static_assert(
    event_row_violation(
        detail::evt_S,
        detail::evt_row_at(event_kind_escape, detail::evt_e, false, 0.0,
                           detail::evt_kinematics(event_kind_scatter))) ==
            event_row_ok &&
        event_row_violation(
            detail::evt_S,
            detail::evt_row_at(event_kind_escape, detail::evt_e, false, 0.0,
                               detail::evt_kinematics(event_kind_step_end))) ==
            event_row_ok &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(
                detail::evt_row_at(event_kind_escape, detail::evt_e, false,
                                   0.0,
                                   detail::evt_kinematics(event_kind_scatter)),
                ev_col_dt, 0.125)) == event_row_bad_competition,
    "an escape row may hold any competition winner (the domain exit "
    "overrides it), but its dt is still the recomputed dt_event");
static_assert(
    !event_row_recomputes(detail::evt_good_diffusion) &&
        event_row_violation(detail::evt_S, detail::evt_good_diffusion) ==
            event_row_ok &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_cell,
                                             ev_col_u4, 0.5)) ==
            event_row_extra_draw &&
        event_row_bad_competition == 9,
    "the competition rule skips diffusion rows (their four slots are "
    "payload, not competition inputs) and is tested after codes 1..8");

// ---------------------------------------------------------------------------
// The diffusion row's own rules ([MCNX-TRP-06..10]): planted violations.
// ---------------------------------------------------------------------------
static_assert(
    ev_col_dif_t_adv == 21 && ev_col_dif_t_free == 22 &&
        ev_col_dif_f_free == 23 && ev_col_dif_cos_theta2 == 24 &&
        event_diffusion_atom < 0.0 && event_diffusion_atom != event_undrawn &&
        event_diffusion_atom != event_dt_never &&
        event_row_bad_diffusion_cap == 10 &&
        event_row_bad_diffusion_atom == 11 &&
        event_row_bad_diffusion_legs == 12 &&
        event_row_bad_diffusion_angle == 13,
    "the diffusion payload reuses the four competition slots (no widening), "
    "the atom sentinel is a value of its own, and the diffusion codes are "
    "appended after the competition code");
static_assert(
    detail::evt_good_diffusion.v[ev_col_dt] == 0.4375 &&
        detail::evt_good_diffusion.v[ev_col_dif_t_adv] == 0.328125 &&
        detail::evt_good_diffusion.v[ev_col_dif_t_free] == 0.109375 &&
        detail::evt_good_diffusion.v[ev_col_dif_f_free] == 0.25 &&
        detail::evt_good_diffusion.v[ev_col_dif_cos_theta2] == 0.5 &&
        detail::evt_good_diffusion.v[ev_col_dif_t_adv] +
                detail::evt_good_diffusion.v[ev_col_dif_t_free] ==
            detail::evt_good_diffusion.v[ev_col_dt],
    "a continuous-branch diffusion row logs the remainder, the two legs that "
    "sum to it, f_free and cos theta_2");
static_assert(
    event_row_violation(detail::evt_S, detail::evt_good_atom) ==
            event_row_ok &&
        detail::evt_good_atom.v[ev_col_dif_f_free] == event_diffusion_atom &&
        detail::evt_good_atom.v[ev_col_dif_t_adv] == 0.0 &&
        detail::evt_good_atom.v[ev_col_dif_t_free] ==
            detail::evt_good_atom.v[ev_col_dt] &&
        detail::evt_good_atom.v[ev_col_dif_cos_theta2] == 1.0 &&
        detail::evt_good_atom.v[ev_col_ndraw] == 5.0,
    "[MCNX-TRP-07], [MCNX-TRP-10] an atom-branch row carries the sentinel, "
    "all five draws, no advection leg and cos theta_2 = 1");
static_assert(
    event_row_violation(
        detail::evt_S,
        detail::evt_diffusion_row_at(detail::evt_e, detail::evt_dif_dt, 0.0,
                                     false, -1.0)) == event_row_ok &&
        event_row_violation(
            detail::evt_S,
            detail::evt_diffusion_row_at(detail::evt_e, detail::evt_dif_dt,
                                         1.0, false, 0.25)) == event_row_ok,
    "the end points of the continuous branch conform: f_free = 0 (pure "
    "advection) and a clamped f_free = 1 that is not the atom");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_diffusion,
                                         ev_col_dif_f_free, 1.25)) ==
            event_row_bad_diffusion_cap &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_f_free, -0.25)) ==
            event_row_bad_diffusion_cap &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_f_free,
                                             event_undrawn)) ==
            event_row_bad_diffusion_cap &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_f_free,
                                             event_dt_never)) ==
            event_row_bad_diffusion_cap,
    "[MCNX-TRP-08] the audit rejects a displacement beyond the causal cap "
    "r_d <= Dt'_rem (f_free above 1), a negative one, and a sentinel that is "
    "not the atom's");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_atom,
                                         ev_col_dif_cos_theta2, 0.5)) ==
            event_row_bad_diffusion_atom &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(detail::evt_good_atom, ev_col_dif_cos_theta2,
                             0.99999999999999989)) ==
            event_row_bad_diffusion_atom &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_atom,
                                             ev_col_dif_t_adv, 0.125)) ==
            event_row_bad_diffusion_atom &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(detail::evt_good_diffusion, ev_col_dif_f_free,
                             event_diffusion_atom)) ==
            event_row_bad_diffusion_atom,
    "[MCNX-TRP-10] the audit rejects an atom-branch row whose cos theta_2 is "
    "not exactly 1 or that has an advection leg");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_diffusion,
                                         ev_col_dt, 0.125)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_t_free, 0.125)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_t_adv, 0.25)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(
            detail::evt_S,
            detail::evt_swapped(detail::evt_good_diffusion, ev_col_dif_t_adv,
                                ev_col_dif_t_free)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_f_free, 0.5)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_atom,
                                             ev_col_dif_t_free, 0.25)) ==
            event_row_bad_diffusion_legs &&
        event_row_violation(
            detail::evt_S,
            detail::evt_diffusion_row_at(detail::evt_e, 0.0, 0.25, false,
                                         0.5)) ==
            event_row_bad_diffusion_legs,
    "[MCNX-TRP-09] the audit rejects legs that do not sum to the remainder "
    "bitwise, legs that sum to it but are not the split of the logged f_free "
    "(swapped, or a changed f_free), an atom row that does not push over "
    "the whole remainder, and an episode over no remainder");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_diffusion,
                                         ev_col_dif_cos_theta2, 1.25)) ==
            event_row_bad_diffusion_angle &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_dif_cos_theta2, -1.5)) ==
            event_row_bad_diffusion_angle,
    "[MCNX-TRP-10] the audit rejects a cos theta_2 outside [-1, 1]");
static_assert(
    event_row_violation(detail::evt_S,
                        detail::evt_with(detail::evt_good_diffusion,
                                         ev_col_res_nu, 2.0e-14)) ==
            event_row_bad_residual &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_atom,
                                             ev_col_res_null, 1.5e-14)) ==
            event_row_bad_residual &&
        event_row_violation(detail::evt_S,
                            detail::evt_with(detail::evt_good_diffusion,
                                             ev_col_res_nu, -1.0e-16)) ==
            event_row_bad_residual,
    "[MCNX-TRP-10] the audit rejects a diffusion row whose redrawn momentum "
    "misses the elasticity or null bound of 1e-14");
static_assert(
    event_row_violation(
        detail::evt_S,
        detail::evt_row_at(event_kind_cell_exit, detail::evt_e, false, 0.0,
                           {0.5, 0.0, 0.125, 0.25})) ==
            event_row_bad_competition &&
        event_row_violation(
            detail::evt_S,
            detail::evt_with(
                detail::evt_row_at(event_kind_cell_exit, detail::evt_e, false,
                                   0.0, {0.5, 0.0, 0.125, 0.25}),
                ev_col_dt, 0.0)) == event_row_ok,
    "a cell-exit row with dt = 0 is legal when its logged exit bound is 0");

// Missing terminator, and rows after a removal.
static_assert(
    detail::evt_seq2(event_kind_scatter, 1, event_kind_cell_exit, 2) ==
            event_seq_no_terminator &&
        detail::evt_seq2(event_kind_cell_exit, 1, event_kind_step_end, 2) ==
            event_seq_no_terminator &&
        detail::evt_seq2(event_kind_cell_exit, 1, event_kind_absorb, 4) ==
            event_seq_no_terminator &&
        detail::evt_seq3(event_kind_step_end, 1, event_kind_scatter, 2,
                         event_kind_scatter, 3) == event_seq_no_terminator,
    "[MCNX-INT-02] the audit rejects a packet whose step ended on a scatter "
    "or cell-exit row and that logs a row in a later step");
static_assert(
    detail::evt_seq2(event_kind_scatter, 1, event_kind_cell_exit, 1) ==
            event_seq_ok &&
        detail::evt_seq2(event_kind_cell_exit, 1, event_kind_scatter, 1) ==
            event_seq_ok &&
        detail::evt_seq1(event_kind_cell_exit, 1u, 1) == event_seq_ok &&
        detail::evt_seq1(event_kind_scatter, 1u, 1) == event_seq_ok &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_cell_exit, 1,
                         event_kind_step_end, 1) == event_seq_ok &&
        detail::evt_seq3(event_kind_step_end, 1, event_kind_cell_exit, 2,
                         event_kind_absorb, 2) == event_seq_ok &&
        detail::evt_seq3(event_kind_step_end, 1, event_kind_step_end, 2,
                         event_kind_escape, 3) == event_seq_ok,
    "a step may hold scatter and cell-exit rows before its terminator, and "
    "a non-terminal last row with nothing after it is the row-less exit: "
    "both are accepted");
static_assert(
    detail::evt_seq2(event_kind_absorb, 1, event_kind_cell_exit, 1) ==
            event_seq_after_removal &&
        detail::evt_seq2(event_kind_absorb, 1, event_kind_step_end, 2) ==
            event_seq_after_removal &&
        detail::evt_seq2(event_kind_escape, 1, event_kind_scatter, 1) ==
            event_seq_after_removal &&
        detail::evt_seq2(event_kind_escape, 1, event_kind_cell_exit, 2) ==
            event_seq_after_removal &&
        detail::evt_seq3(event_kind_cell_exit, 1, event_kind_absorb, 1,
                         event_kind_diffusion, 2) == event_seq_after_removal,
    "[MCNX-INT-03], [MCNX-GPU-04] the audit rejects any row after an absorb "
    "row, and any row after an escape row");
static_assert(
    detail::evt_seq2(event_kind_step_end, 1, event_kind_cell_exit, 1) ==
            event_seq_after_step_end &&
        detail::evt_seq2(event_kind_step_end, 1, event_kind_cell_exit, 2) ==
            event_seq_ok &&
        detail::evt_seq1(event_kind_cell_exit, 2u, 1) == event_seq_first_e &&
        detail::evt_seq2_altered(3u, ev_col_w, 1.25) == event_seq_e_gap &&
        detail::evt_seq2_altered(1u, ev_col_w, 1.25) == event_seq_e_gap &&
        detail::evt_seq2_altered(2u, ev_col_w, 1.25) == event_seq_ok &&
        detail::evt_seq2_altered(2u, ev_col_w, 2.5) == event_seq_changed &&
        detail::evt_seq2_altered(2u, ev_col_species, 1.0) ==
            event_seq_changed,
    "the sequence rules the audit already had: no row after a step-end row "
    "of the same step, first e = 1, e + 1 with none missing or repeated, "
    "constant weight and species");

// The diffusion row in a packet's sequence ([MCNX-TRP-06]).
static_assert(
    detail::evt_seq2(event_kind_scatter, 1, event_kind_diffusion, 1) ==
            event_seq_ok &&
        detail::evt_seq3(event_kind_cell_exit, 1, event_kind_scatter, 1,
                         event_kind_diffusion, 1) == event_seq_ok &&
        detail::evt_seq3(event_kind_step_end, 1, event_kind_scatter, 2,
                         event_kind_diffusion, 2) == event_seq_ok &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_cell_exit, 2) == event_seq_ok &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_scatter, 2) == event_seq_ok,
    "a diffusion row directly after a scatter row of the same step is "
    "accepted, it ends that step, and the packet goes on in the next one");
static_assert(
    detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                     event_kind_diffusion, 1) == event_seq_after_step_end &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_scatter, 1) == event_seq_after_step_end &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_cell_exit, 1) ==
            event_seq_after_step_end &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_step_end, 1) == event_seq_after_step_end &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_absorb, 1) == event_seq_after_step_end,
    "[MCNX-TRP-06] the audit rejects a second diffusion episode of the same "
    "(packet, step), and any sampling episode, absorption included, after "
    "the diffusion episode in that step");
static_assert(
    detail::evt_seq2(event_kind_cell_exit, 1, event_kind_diffusion, 1) ==
            event_seq_diffusion_no_scatter &&
        detail::evt_seq2(event_kind_step_end, 1, event_kind_diffusion, 2) ==
            event_seq_diffusion_no_scatter &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_diffusion, 1,
                         event_kind_diffusion, 2) ==
            event_seq_diffusion_no_scatter &&
        detail::evt_seq3(event_kind_scatter, 1, event_kind_cell_exit, 1,
                         event_kind_diffusion, 1) ==
            event_seq_diffusion_no_scatter &&
        detail::evt_seq1(event_kind_diffusion, 1u, 1) ==
            event_seq_diffusion_no_scatter &&
        detail::evt_seq1(event_kind_diffusion, 2u, 1) == event_seq_first_e &&
        event_seq_diffusion_no_scatter == 7,
    "[MCNX-TRP-06] the audit rejects a diffusion episode without a performed "
    "scattering directly before it in the same step: after a cell exit, at "
    "the start of a step, or as a packet's first row (where a wrong first e "
    "keeps precedence)");
static_assert(
    detail::evt_seq2(event_kind_scatter, 1, event_kind_diffusion, 2) ==
            event_seq_no_terminator &&
        detail::evt_seq2(event_kind_cell_exit, 1, event_kind_diffusion, 2) ==
            event_seq_no_terminator,
    "a diffusion row in a later step than the scatter or cell-exit row "
    "before it is the missing-terminator violation: the exemption the rule "
    "once had next to diffusion rows is gone");
static_assert(
    detail::evt_seq2_dif_altered(ev_col_dt, 0.25) ==
            event_seq_diffusion_remainder &&
        detail::evt_seq2_dif_altered(ev_col_dt, 0.5) ==
            event_seq_diffusion_remainder &&
        detail::evt_seq2_dif_altered(ev_col_dt, detail::evt_dif_dt) ==
            event_seq_ok &&
        event_seq_diffusion_remainder == 8,
    "[MCNX-TRP-06] the audit rejects a diffusion episode that does not run "
    "over exactly the remainder its scattering left (the scatter row's "
    "dt_rem - dt, bitwise), e.g. over the pre-scatter remainder");

// Cell-face rule.
static_assert(
    detail::evt_face(0.25, 0.1, 0.6).on_face() &&
        detail::evt_face(0.25, 0.1, 0.6).residual == 0.0 &&
        detail::evt_face(0.25, 0.1, 0.6).axis == 0 &&
        detail::evt_face(0.1, 0.6, -0.75).on_face() &&
        detail::evt_face(0.1, 0.6, -0.75).axis == 2 &&
        detail::evt_face(0.1, -1.0, 0.6).on_face() &&
        detail::evt_face(0.1, 1.0, 0.6).residual == 0.0,
    "a position bitwise on a cell face, on any axis and on the domain "
    "boundary, has residual 0");
static_assert(
    detail::evt_face(0.25 - detail::evt_ulp_below_quarter, 0.1, 0.6)
            .on_face() &&
        detail::evt_face(0.25 - detail::evt_ulp_below_quarter, 0.1, 0.6)
                .residual == detail::evt_ulp_below_quarter &&
        detail::evt_face(0.25 + detail::evt_ulp_above_quarter, 0.1, 0.6)
            .on_face() &&
        detail::evt_face(0.1, 6.9e-18, 0.6).on_face() &&
        detail::evt_face(0.1, -6.9e-18, 0.6).axis == 1 &&
        detail::evt_face(0.1, 0.6,
                         0.25 * cell_exit_inflate)
            .on_face(),
    "a position one ulp either side of a face, one of order 1e-17 beside "
    "the face at 0, and the inflated overshoot of a whole cell are on the "
    "face within the bound");
static_assert(
    !detail::evt_face(0.125, 0.375, -0.625).on_face() &&
        detail::evt_face(0.125, 0.375, -0.625).residual == 0.125 &&
        !detail::evt_face(0.1, 0.6, 0.3).on_face() &&
        !detail::evt_face(0.25 + 1.0e-14, 0.1, 0.6).on_face() &&
        !detail::evt_face(0.25 - 1.0e-14, 0.1, 0.6).on_face() &&
        !detail::evt_face(0.1, 1.0e-14, 0.6).on_face(),
    "the face rule rejects a mid-cell position and one 1e-14 off a face");
static_assert(
    event_face_bound(-1.0, 1.0, 0.25) ==
            (cell_exit_inflate - 1.0) * 0.25 +
                event_face_roundoff_ulps *
                    std::numeric_limits<double>::epsilon() &&
        event_face_bound(-1.0, 1.0, 0.25) < 1.0e-14 &&
        cell_exit_inflate ==
            1.0 + 4.0 * std::numeric_limits<double>::epsilon(),
    "the face bound is the documented exit inflation of one cell plus a few "
    "ulps of the domain scale: machine tier");
static_assert(
    detail::evt_row_face(detail::evt_good_cell).on_face() &&
        detail::evt_row_face(detail::evt_good_cell).axis == 1 &&
        detail::evt_row_face(detail::evt_good_cell).residual == 0.0 &&
        detail::evt_row_face(
            detail::evt_with(detail::evt_good_cell, ev_col_y, -0.3))
                .axis == 2 &&
        !detail::evt_row_face(
             detail::evt_with(detail::evt_with(detail::evt_good_cell, ev_col_y,
                                               -0.3),
                              ev_col_z, 0.4))
             .on_face(),
    "the row form of the face check reads the row's position columns "
    "(the fixture row sits on the faces y = -0.25 and z = 0.5)");

} // namespace MCNuX

#endif // MCNUX_EVENTLOG_HXX
