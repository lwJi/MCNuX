// Host side of the per-packet event log (mcnux_eventlog.hxx): the per-step
// record the two episode passes fold their device rows into, and
// MCNuX_EventLog, which writes the record to MCNuX::mcnux_event_log and
// audits it (specs/verification-suite-design.md [MCNX-VER-06];
// specs/neutrino-matter-interactions.md [MCNX-INT-06] and its Verification
// bullets "Elasticity", "Discreteness", "Draw-map audit"; [MCNX-INT-01],
// [MCNX-INT-02]: the episode kinematics / competition audit).
//
// The record is per transport step, not run-cumulative: MCNuX_EpisodeDriver
// empties it, the driver and the creation-step remainder pass of
// MCNuX_Emission add their rows, and MCNuX_EventLog consumes it after both.
// The output files carry the iteration, so no step index is stored.
//
// The audit has three parts, each a constexpr rule set of the header that is
// compile-time tested to reject each kind of bad input. Per row:
// event_row_violation(), the draw map and the [MCNX-INT-02] competition
// recomputed from the row's own logged times. Per cell-exit row:
// event_row_face_check() against the level-0 geometry, the position on a
// cell face within the documented exit inflation (scope limits in the
// header banner: constant metric, single level). Across the run, per packet
// key q, in function-static state (the MCNuX_IdContractCheck idiom):
// event_sequence_violation() — the first episode has e = 1, e advances by
// exactly 1 from one episode to the next across steps, nothing follows an
// absorb or escape row, nothing follows a step-end or diffusion row within
// the same step, the weight and species never change, a step that a later
// row shows to be over ended with a step-end, absorb, escape or diffusion
// row, and a diffusion row directly follows a scatter row of its step and
// runs over exactly the remainder that scatter left ([MCNX-TRP-06]). The
// diffusion row's own per-row rules ([MCNX-TRP-07..10]: five draws, causal
// cap, leg split, atom identity) are part of event_row_violation(). Any
// violation aborts the run.
//
// Rank-local (the harness runs NPROCS 1); the cross-checks against the
// episode-audit slots and the per-packet sequence state would need a
// reduction over ranks to hold on several.

#include "mcnux_gather.hxx" // includes <carpetx.hxx>; diag_array_size

#include "mcnux_advance.hxx" // episode_audit_num_slots
#include "mcnux_eventlog.hxx"

#include <AMReX_GpuContainers.H>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <cstdint>
#include <map>
#include <vector>

namespace MCNuX {

namespace {

// The rows of the current transport step, in fold order.
std::vector<EventRow> g_step_rows;

const char *violation_text(const int code) {
  switch (code) {
  case event_row_bad_key:
    return "q or e is not a valid draw key";
  case event_row_bad_kind:
    return "unknown episode outcome code";
  case event_row_bad_ndraw:
    return "draw count is not 4 (scattering) / 5 (diffusion) / 2 (otherwise)";
  case event_row_bad_channel:
    return "the k = 0, 1 uniforms are not u(S, q, e, 0), u(S, q, e, 1)";
  case event_row_bad_direction:
    return "the k = 2, 3 uniforms are not u(S, q, e, 2), u(S, q, e, 3)";
  case event_row_extra_draw:
    return "a draw in a slot the episode did not consume (k = 2, 3 without "
           "scattering, or k = 4 on a discrete episode)";
  case event_row_bad_residual:
    return "elasticity or null-closure residual outside [0, 1e-14]";
  case event_row_bad_diffusion_cap:
    return "diffusion episode: f_free = r_d / Dt'_rem is neither in [0, 1] "
           "nor the atom sentinel (causal cap r_d <= Dt'_rem, [MCNX-TRP-08])";
  case event_row_bad_diffusion_atom:
    return "diffusion episode on the no-scatter atom: cos theta_2 is not "
           "exactly 1 or the advection leg is not exactly 0 ([MCNX-TRP-10])";
  case event_row_bad_diffusion_legs:
    return "diffusion episode: the two leg durations are not the exact split "
           "of the logged remainder (t_adv + t_free == Dt_rem bitwise, "
           "Dt_rem > 0; [MCNX-TRP-09])";
  case event_row_bad_diffusion_angle:
    return "diffusion episode: cos theta_2 outside [-1, 1] ([MCNX-TRP-10])";
  case event_row_bad_diffusion:
    return "the diffusion uniforms are not u(S, q, e, 0..4)";
  case event_row_bad_competition:
    return "the logged outcome or segment length is not the [MCNX-INT-02] "
           "competition of the logged dt_s, dt_a, dt_exit, dt_rem";
  default:
    return "unknown rule";
  }
}

const char *sequence_text(const int code) {
  switch (code) {
  case event_seq_first_e:
    return "the packet's first episode does not have e = 1 ([MCNX-INT-06])";
  case event_seq_after_removal:
    return "an episode after the packet was absorbed or escaped "
           "([MCNX-INT-03], [MCNX-GPU-04])";
  case event_seq_after_step_end:
    return "an episode after the packet's step-end or diffusion episode of "
           "the same step ([MCNX-INT-02]; [MCNX-TRP-06]: one diffusion "
           "episode finishes the step)";
  case event_seq_e_gap:
    return "every episode must advance e by exactly 1, with none missing, "
           "repeated or reordered ([MCNX-INT-06])";
  case event_seq_changed:
    return "the packet changed weight or species ([MCNX-PKT-01], "
           "[MCNX-GPU-04])";
  case event_seq_no_terminator:
    return "the packet's previous step ended on a scatter or cell-exit row; "
           "a step ends with a step-end, absorb, escape or diffusion row, or "
           "the packet logs no later row ([MCNX-INT-02])";
  case event_seq_diffusion_no_scatter:
    return "a diffusion episode that does not directly follow a performed "
           "scattering of the same packet in the same step ([MCNX-TRP-06])";
  case event_seq_diffusion_remainder:
    return "a diffusion episode whose dt is not the step remainder its "
           "scattering left, bitwise ([MCNX-TRP-06])";
  default:
    return "unknown rule";
  }
}

} // namespace

int event_log_capacity() {
  return diag_array_size("MCNuX::mcnux_event_log");
}

void reset_event_log_step() { g_step_rows.clear(); }

void fold_event_log(const amrex::Gpu::DeviceVector<double> &rows_dev,
                    const amrex::Gpu::DeviceVector<int> &count_dev,
                    const amrex::Gpu::DeviceVector<double> &audit_dev,
                    const char *const who) {
  int attempts = 0;
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, count_dev.begin(),
                   count_dev.end(), &attempts);
  const long capacity = long(rows_dev.size()) / event_row_width;
  if (attempts > capacity)
    CCTK_VERROR("MCNuX event log (%s): %d episodes in this pass but the "
                "buffer holds %ld rows; raise SIZE of MCNuX::mcnux_event_log "
                "(MCNuX/interface.ccl). Nothing is truncated.",
                who, attempts, capacity);

  std::vector<double> host(rows_dev.size(), 0.0);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, rows_dev.begin(), rows_dev.end(),
                   host.begin());

  long n_scatter = 0, n_absorb = 0, n_diffusion = 0;
  for (int r = 0; r < attempts; ++r) {
    EventRow row;
    std::copy_n(host.begin() + std::size_t(r) * event_row_width,
                event_row_width, row.v);
    const double qd = row.v[ev_col_q];
    if (!(qd >= 1.0) || !(qd < double(event_q_exact_limit)) ||
        double(static_cast<std::uint64_t>(qd)) != qd)
      CCTK_VERROR("MCNuX event log (%s): packet key %.17g is not exactly "
                  "representable in the log's binary64 column (keys must be "
                  "integers in [1, 2^53))",
                  who, qd);
    if (row.v[ev_col_kind] == double(event_kind_scatter))
      ++n_scatter;
    if (row.v[ev_col_kind] == double(event_kind_absorb))
      ++n_absorb;
    if (row.v[ev_col_kind] == double(event_kind_diffusion))
      ++n_diffusion;
    g_step_rows.push_back(row);
  }

  // The same pass's episode-audit buffer counts every episode, scattering,
  // absorption and diffusion hand-off independently of the log
  // (mcnux_advance.hxx slots 11, 10, 13, 16): a row lost or duplicated shows
  // up here. Slot 16 is counted where the [MCNX-TRP-06] criterion is found
  // to hold, not where the row is appended, so it also shows a hand-off
  // without its diffusion row, or a diffusion row without a hand-off.
  std::vector<double> a(episode_audit_num_slots, 0.0);
  if (long(audit_dev.size()) != episode_audit_num_slots)
    CCTK_VERROR("MCNuX event log (%s): episode-audit buffer has %ld slots, "
                "expected %d",
                who, long(audit_dev.size()), episode_audit_num_slots);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, audit_dev.begin(),
                   audit_dev.end(), a.begin());
  if (double(attempts) != a[11] || double(n_scatter) != a[10] ||
      double(n_absorb) != a[13] || double(n_diffusion) != a[16])
    CCTK_VERROR("MCNuX event log (%s): logged %d episodes, %ld scatterings, "
                "%ld absorptions, %ld diffusion episodes, but the pass's "
                "episode audit counted %ld, %ld, %ld, %ld",
                who, attempts, n_scatter, n_absorb, n_diffusion, long(a[11]),
                long(a[10]), long(a[13]), long(a[16]));

  CCTK_VINFO("MCNuX event log %s: %d rows (%ld scatter, %ld absorb, %ld "
             "diffusion)",
             who, attempts, n_scatter, n_absorb, n_diffusion);
}

extern "C" void MCNuX_EventLog(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_EventLog;
  DECLARE_CCTK_PARAMETERS;

  CCTK_REAL *const cols[event_row_width] = {
      evl_q,  evl_e,   evl_kind,   evl_ndraw,   evl_u0, evl_u1, evl_u2,
      evl_u3, evl_species, evl_w,  evl_nu,      evl_dt, evl_x,  evl_y,
      evl_z,  evl_dx,  evl_dy,     evl_dz,      evl_res_nu, evl_res_null,
      evl_u4, evl_dt_rem, evl_dt_exit, evl_dt_s, evl_dt_a};

  const int nrows = event_log_capacity();
  for (int c = 0; c < event_row_width; ++c)
    for (int r = 0; r < nrows; ++r)
      cols[c][r] = 0.0;

  // The AT initial leg: no episode has run.
  if (cctk_iteration == 0)
    return;

  // Each packet's rows in its own event order; packets by key. Independent
  // of tile, thread and pass order.
  std::vector<EventRow> rows = g_step_rows;
  std::sort(rows.begin(), rows.end(),
            [](const EventRow &a, const EventRow &b) {
              if (a.v[ev_col_q] != b.v[ev_col_q])
                return a.v[ev_col_q] < b.v[ev_col_q];
              return a.v[ev_col_e] < b.v[ev_col_e];
            });

  if (long(rows.size()) > nrows)
    CCTK_VERROR("MCNuX event log: %zu episodes in iteration %d but "
                "MCNuX::mcnux_event_log has SIZE=%d; raise SIZE "
                "(MCNuX/interface.ccl). Nothing is truncated.",
                rows.size(), int(cctk_iteration), nrows);

  for (std::size_t r = 0; r < rows.size(); ++r)
    for (int c = 0; c < event_row_width; ++c)
      cols[c][r] = rows[r].v[c];

  // ---- Audit ----
  const std::uint64_t S = static_cast<std::uint64_t>(rng_seed);
  static std::map<std::uint64_t, PacketTrace> trace;

  // Level-0 geometry of the cell-face rule, read as the gathers read it
  // (make_fluid_gather). Event-log runs are single-level: a multilevel run
  // with interactions is refused at parameter check.
  const amrex::Geometry &geom = CarpetX::geometry(level_handle(0, 0));
  const double prob_lo[3] = {geom.ProbLo(0), geom.ProbLo(1), geom.ProbLo(2)};
  const double prob_hi[3] = {geom.ProbHi(0), geom.ProbHi(1), geom.ProbHi(2)};
  const double dx[3] = {geom.CellSize(0), geom.CellSize(1), geom.CellSize(2)};

  // Indexed by kind code; the per-row audit has already rejected any code
  // outside 1..event_kind_diffusion.
  long n_kind[event_kind_diffusion + 1] = {};
  long n_recomputed = 0, n_face = 0, n_terminated = 0;
  long n_atom = 0, n_continuous = 0;
  double max_f_free = 0.0;
  double max_res_nu = 0.0, max_res_null = 0.0;
  double max_face_res = 0.0, max_face_ratio = 0.0;
  for (const EventRow &row : rows) {
    const double qd = row.v[ev_col_q];
    const double ed = row.v[ev_col_e];
    const int code = event_row_violation(S, row);
    if (code != event_row_ok)
      CCTK_VERROR("MCNuX event log audit, iteration %d, q = %.17g, e = %.17g, "
                  "kind %.17g: %s (u = %.17g, %.17g, %.17g, %.17g, %.17g; "
                  "ndraw = %.17g; residuals %.17g, %.17g; dt = %.17g; decoded "
                  "dt_rem = %.17g, dt_exit = %.17g, dt_s = %.17g, dt_a = "
                  "%.17g) ([MCNX-INT-06], [MCNX-INT-04], [MCNX-TRP-07], "
                  "[MCNX-INT-02])",
                  int(cctk_iteration), qd, ed, row.v[ev_col_kind],
                  violation_text(code), row.v[ev_col_u0], row.v[ev_col_u1],
                  row.v[ev_col_u2], row.v[ev_col_u3], row.v[ev_col_u4],
                  row.v[ev_col_ndraw], row.v[ev_col_res_nu],
                  row.v[ev_col_res_null], row.v[ev_col_dt],
                  event_time_decode(row.v[ev_col_dt_rem]),
                  event_time_decode(row.v[ev_col_dt_exit]),
                  event_time_decode(row.v[ev_col_dt_s]),
                  event_time_decode(row.v[ev_col_dt_a]));

    const std::uint64_t q = static_cast<std::uint64_t>(qd);
    const int kind = int(row.v[ev_col_kind]);
    ++n_kind[kind];
    // The residual columns are the elasticity and null residuals of the
    // outgoing momentum on scatter and diffusion rows alike (0 elsewhere);
    // only a discrete row's competition was recomputed by the per-row audit
    // above, and a diffusion row was held against its own rules there.
    max_res_nu = std::max(max_res_nu, row.v[ev_col_res_nu]);
    max_res_null = std::max(max_res_null, row.v[ev_col_res_null]);
    if (kind != event_kind_diffusion) {
      ++n_recomputed;
    } else if (row.v[ev_col_dif_f_free] == event_diffusion_atom) {
      ++n_atom;
    } else {
      ++n_continuous;
      max_f_free = std::max(max_f_free, row.v[ev_col_dif_f_free]);
    }

    // A cell-exit episode ends on a cell face, within the documented exit
    // inflation. Not applied to an escape row (it left the grid) or to a
    // diffusion row.
    if (kind == event_kind_cell_exit) {
      const EventFaceCheck f = event_row_face_check(row, prob_lo, prob_hi, dx);
      if (!f.on_face())
        CCTK_VERROR("MCNuX event log audit, iteration %d, q = %.17g, e = "
                    "%.17g: the cell-exit episode ends at (%.17g, %.17g, "
                    "%.17g), which is on no cell face: the nearest face, "
                    "along axis %d, is %.17g away and the bound is %.17g "
                    "(the exit inflation of one cell plus %g ulps of the "
                    "domain scale; prob_lo = (%.17g, %.17g, %.17g), dx = "
                    "(%.17g, %.17g, %.17g)). The rule assumes a metric "
                    "constant along the segment ([MCNX-INT-02])",
                    int(cctk_iteration), qd, ed, row.v[ev_col_x],
                    row.v[ev_col_y], row.v[ev_col_z], f.axis, f.residual,
                    f.bound, event_face_roundoff_ulps, prob_lo[0], prob_lo[1],
                    prob_lo[2], dx[0], dx[1], dx[2]);
      ++n_face;
      max_face_res = std::max(max_face_res, f.residual);
      max_face_ratio = std::max(max_face_ratio, f.residual / f.bound);
    }

    // The per-packet sequence rules (a new key starts from the empty trace).
    PacketTrace &t = trace.try_emplace(q, packet_trace_empty).first->second;
    const int seq = event_sequence_violation(t, row, int(cctk_iteration));
    if (seq != event_seq_ok)
      CCTK_VERROR("MCNuX event log audit, iteration %d: packet q = %llu, row "
                  "e = %.17g, kind %d: %s (previous row: e = %u, kind %d, "
                  "iteration %d; w %.17g -> %.17g, species %.17g -> %.17g)",
                  int(cctk_iteration), static_cast<unsigned long long>(q), ed,
                  kind, sequence_text(seq), unsigned(t.last_e), t.prev_kind,
                  t.prev_iter, t.w, row.v[ev_col_w], t.species,
                  row.v[ev_col_species]);
    if (kind == event_kind_step_end || kind == event_kind_absorb ||
        kind == event_kind_escape || kind == event_kind_diffusion)
      ++n_terminated;
    t = event_sequence_advance(t, row, int(cctk_iteration));
  }

  CCTK_VINFO("MCNuX event log: iteration %d, %zu rows (%ld scatter, %ld "
             "absorb, %ld cell exit, %ld step end, %ld escape, %ld "
             "diffusion), %zu packets traced so far; max elasticity residual "
             "%.3g, max null residual %.3g; draw-map audit passed",
             int(cctk_iteration), rows.size(), n_kind[event_kind_scatter],
             n_kind[event_kind_absorb], n_kind[event_kind_cell_exit],
             n_kind[event_kind_step_end], n_kind[event_kind_escape],
             n_kind[event_kind_diffusion], trace.size(), max_res_nu,
             max_res_null);
  CCTK_VINFO("MCNuX event log: iteration %d, competition audit passed: %ld "
             "rows recomputed from their logged dt_s, dt_a, dt_exit, dt_rem "
             "(exact), %ld cell-exit rows on a cell face (max residual %.3g, "
             "%.3g of the bound), %ld step terminators (step end, absorb, "
             "escape, diffusion)",
             int(cctk_iteration), n_recomputed, n_face, max_face_res,
             max_face_ratio, n_terminated);
  // [MCNX-TRP-06..10]: every diffusion row passed the five-draw recomputation,
  // the causal cap, the exact leg split and the atom identity (per row), and
  // directly followed a scatter row of its step over that scatter's exact
  // remainder with no later row in the step (per packet).
  if (n_atom + n_continuous > 0)
    CCTK_VINFO("MCNuX event log: iteration %d, diffusion audit passed: %ld "
               "diffusion episodes (%ld atom branch, %ld continuous branch, "
               "max continuous f_free %.17g), each after a performed "
               "scattering, five draws at one e, legs summing to the "
               "remainder exactly",
               int(cctk_iteration), n_atom + n_continuous, n_atom,
               n_continuous, max_f_free);
}

} // namespace MCNuX
