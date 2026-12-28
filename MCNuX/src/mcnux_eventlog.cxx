// Host side of the per-packet event log (mcnux_eventlog.hxx): the per-step
// record the two episode passes fold their device rows into, and
// MCNuX_EventLog, which writes the record to MCNuX::mcnux_event_log and
// audits it (specs/verification-suite-design.md [MCNX-VER-06];
// specs/neutrino-matter-interactions.md [MCNX-INT-06] and its Verification
// bullets "Elasticity", "Discreteness", "Draw-map audit").
//
// The record is per transport step, not run-cumulative: MCNuX_EpisodeDriver
// empties it, the driver and the creation-step remainder pass of
// MCNuX_Emission add their rows, and MCNuX_EventLog consumes it after both.
// The output files carry the iteration, so no step index is stored.
//
// The audit has two parts. Per row: event_row_violation() (the header's
// constexpr rule set, compile-time tested to reject each kind of bad row).
// Across the run, per packet key q, in function-static state (the
// MCNuX_IdContractCheck idiom): the first episode has e = 1, e advances by
// exactly 1 from one episode to the next across steps, nothing follows an
// absorb or escape row, nothing follows a step-end row within the same step,
// and the weight and species never change. Any violation aborts the run.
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
  case event_row_bad_diffusion:
    return "the diffusion uniforms are not u(S, q, e, 0..4)";
  default:
    return "unknown rule";
  }
}

// What the audit remembers about one packet between rows and steps.
struct PacketTrace {
  std::uint32_t last_e;
  double w;
  double species;
  bool removed;       // an absorb or escape row has been seen
  int step_end_iter;  // iteration of the last step-end row, or -1
};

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

  long n_scatter = 0, n_absorb = 0;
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
    g_step_rows.push_back(row);
  }

  // The same pass's episode-audit buffer counts every episode, scattering
  // and absorption independently of the log (mcnux_advance.hxx slots 11, 10,
  // 13): a row lost or duplicated shows up here.
  std::vector<double> a(episode_audit_num_slots, 0.0);
  if (long(audit_dev.size()) != episode_audit_num_slots)
    CCTK_VERROR("MCNuX event log (%s): episode-audit buffer has %ld slots, "
                "expected %d",
                who, long(audit_dev.size()), episode_audit_num_slots);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, audit_dev.begin(),
                   audit_dev.end(), a.begin());
  if (double(attempts) != a[11] || double(n_scatter) != a[10] ||
      double(n_absorb) != a[13])
    CCTK_VERROR("MCNuX event log (%s): logged %d episodes, %ld scatterings, "
                "%ld absorptions, but the pass's episode audit counted %ld, "
                "%ld, %ld",
                who, attempts, n_scatter, n_absorb, long(a[11]), long(a[10]),
                long(a[13]));

  CCTK_VINFO("MCNuX event log %s: %d rows (%ld scatter, %ld absorb)", who,
             attempts, n_scatter, n_absorb);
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

  // Indexed by kind code; the per-row audit has already rejected any code
  // outside 1..event_kind_diffusion.
  long n_kind[event_kind_diffusion + 1] = {};
  double max_res_nu = 0.0, max_res_null = 0.0;
  for (const EventRow &row : rows) {
    const double qd = row.v[ev_col_q];
    const double ed = row.v[ev_col_e];
    const int code = event_row_violation(S, row);
    if (code != event_row_ok)
      CCTK_VERROR("MCNuX event log audit, iteration %d, q = %.17g, e = %.17g, "
                  "kind %.17g: %s (u = %.17g, %.17g, %.17g, %.17g, %.17g; "
                  "ndraw = %.17g; residuals %.17g, %.17g) ([MCNX-INT-06], "
                  "[MCNX-INT-04], [MCNX-TRP-07])",
                  int(cctk_iteration), qd, ed, row.v[ev_col_kind],
                  violation_text(code), row.v[ev_col_u0], row.v[ev_col_u1],
                  row.v[ev_col_u2], row.v[ev_col_u3], row.v[ev_col_u4],
                  row.v[ev_col_ndraw], row.v[ev_col_res_nu],
                  row.v[ev_col_res_null]);

    const std::uint64_t q = static_cast<std::uint64_t>(qd);
    const std::uint32_t e = static_cast<std::uint32_t>(ed);
    const int kind = int(row.v[ev_col_kind]);
    ++n_kind[kind];
    // The residual columns are residuals on discrete rows only (a diffusion
    // row's are kind-specific payload).
    if (kind != event_kind_diffusion) {
      max_res_nu = std::max(max_res_nu, row.v[ev_col_res_nu]);
      max_res_null = std::max(max_res_null, row.v[ev_col_res_null]);
    }

    const auto it = trace.find(q);
    if (it == trace.end()) {
      // Creation leaves e = 0, so the first episode of any packet is e = 1.
      if (e != 1u)
        CCTK_VERROR("MCNuX event log audit, iteration %d: the first episode "
                    "of packet q = %llu has e = %u, expected 1 "
                    "([MCNX-INT-06])",
                    int(cctk_iteration), static_cast<unsigned long long>(q),
                    unsigned(e));
      trace.emplace(q, PacketTrace{e, row.v[ev_col_w], row.v[ev_col_species],
                                   false, -1});
    } else {
      PacketTrace &t = it->second;
      if (t.removed)
        CCTK_VERROR("MCNuX event log audit, iteration %d: packet q = %llu "
                    "has an episode (e = %u) after it was absorbed or "
                    "escaped ([MCNX-INT-03], [MCNX-GPU-04])",
                    int(cctk_iteration), static_cast<unsigned long long>(q),
                    unsigned(e));
      if (t.step_end_iter == int(cctk_iteration))
        CCTK_VERROR("MCNuX event log audit, iteration %d: packet q = %llu "
                    "has an episode (e = %u) after its step-end episode of "
                    "the same step ([MCNX-INT-02])",
                    int(cctk_iteration), static_cast<unsigned long long>(q),
                    unsigned(e));
      if (e != t.last_e + 1u)
        CCTK_VERROR("MCNuX event log audit, iteration %d: packet q = %llu "
                    "goes from e = %u to e = %u; every episode must advance "
                    "e by exactly 1, with none missing, repeated or "
                    "reordered ([MCNX-INT-06])",
                    int(cctk_iteration), static_cast<unsigned long long>(q),
                    unsigned(t.last_e), unsigned(e));
      if (row.v[ev_col_w] != t.w || row.v[ev_col_species] != t.species)
        CCTK_VERROR("MCNuX event log audit, iteration %d: packet q = %llu "
                    "changed weight or species (w %.17g -> %.17g, species "
                    "%.17g -> %.17g) ([MCNX-PKT-01], [MCNX-GPU-04])",
                    int(cctk_iteration), static_cast<unsigned long long>(q),
                    t.w, row.v[ev_col_w], t.species, row.v[ev_col_species]);
      t.last_e = e;
    }
    PacketTrace &t = trace.find(q)->second;
    if (kind == event_kind_absorb || kind == event_kind_escape)
      t.removed = true;
    if (kind == event_kind_step_end)
      t.step_end_iter = int(cctk_iteration);
    // Whether a diffusion row ends its packet's step is the rule of the
    // diffusion episode's own task; no rule is applied to it here.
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
}

} // namespace MCNuX
