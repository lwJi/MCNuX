#ifndef MCNUX_ADVANCE_HXX
#define MCNUX_ADVANCE_HXX

// The shared per-packet advance: the ONE copy of the code that moves a packet
// over a coordinate-time budget dt_start, in its two production forms —
//   * FreeStreamAdvance: the cellwise geodesic push (specs/
//     geodesic-propagation.md), no interactions;
//   * EpisodeAdvance: the sampling-episode loop of specs/
//     neutrino-matter-interactions.md [MCNX-INT-01..06] (geodesic segments
//     punctuated by cell crossings, elastic scattering, and absorption), and
//     the diffusion-regime entry of specs/trapped-regime-treatment.md
//     [MCNX-TRP-06], [MCNX-TRP-07]: after every performed scattering the
//     criterion kappa_s' Dt'_rem > tau_diff is evaluated in the scattering
//     cell, and when it holds the packet's step is finished by exactly one
//     diffusion episode (the operators of mcnux_diffusion.hxx and
//     mcnux_diffusion_legs.hxx, called here and nowhere else in production).
// Both end with the escape check of [MCNX-GPU-05] and the state write-back.
//
// Both also enforce the excursion-bound clause of [MCNX-GPU-05]
// (mcnux_excursion.hxx): every position or cell at which they gather the
// metric, read the fluid state or deposit, and the end-of-step position, is
// classified against the bound of the packet's starting box BEFORE the
// access. Beyond the bound and outside the domain the packet takes the escape
// path; beyond it inside the domain the packet is counted into exc_ptr, moves
// and deposits no further, and the caller's ExcursionGuard::fold
// (mcnux_gather.hxx) aborts the run. xbound and exc_ptr are mandatory at
// every construction site: the kernels dereference exc_ptr unconditionally.
//
// Callers: MCNuX_GeodesicPush (mcnux_geodesic.cxx) and MCNuX_EpisodeDriver
// (mcnux_interactions.cxx) advance pre-existing packets by the full transport
// step; the remainder pass of MCNuX_Emission (mcnux_emission.cxx) advances
// each newly created packet from its creation time to the end of its creation
// step ([MCNX-PKT-03], [MCNX-INT-02] episode point 1).
//
// Two time intervals, never to be conflated: dt_start is the packet's own
// time BUDGET; EpisodeAdvance::dt_step is the full transport step that
// NORMALIZES every deposit ([MCNX-HYD-02]/[MCNX-HYD-05] pairing), whatever
// the budget.
//
// Both functors invalidate removed packets in place (make_invalid); the caller
// owes a Redistribute() afterwards, and folds the device buffers.

#include "mcnux_coefficients.hxx"
#include "mcnux_deposit.hxx"
#include "mcnux_diffusion.hxx"
#include "mcnux_diffusion_legs.hxx"
#include "mcnux_emission.hxx" // packet_rng_key
#include "mcnux_escape.hxx"
#include "mcnux_eventlog.hxx"
#include "mcnux_excursion.hxx"
#include "mcnux_fluid.hxx"
#include "mcnux_geodesic.hxx"
#include "mcnux_interactions.hxx"
#include "mcnux_particles.hxx"
#include "mcnux_srcterms.hxx"
#include "mcnux_table_range.hxx"
#include "mcnux_tetrad.hxx"
#include "mcnux_trp.hxx"
#include "mcnux_units.hxx"

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Particle.H>

#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace MCNuX {

// Per-packet episode cap: the bound of the device-side episode loop, so that
// no kernel can run without end. It is REACHABLE: every scattering event ends
// one episode ([MCNX-INT-02]), so a packet needs about kappa_s[code] * dt
// episodes per step, and a large enough scattering opacity exceeds any fixed
// cap (a stall of the cell-exit tracking would too, though the entry
// adjustment of the episode loop gives exact face landings a strictly positive
// exit time) — unless the diffusion criterion of [MCNX-TRP-06] hands the
// packet off first, which at the default tau_diff it does long before the
// cap. The one diffusion episode that finishes a step is taken outside the
// loop's count: a packet may run max_episodes_per_step sampling episodes and
// then one diffusion episode. [MCNX-INT-02] knows no "cap" ending — an episode ends by event,
// cell exit or step end — so a packet that reaches the cap with time left in
// its step is a FATAL error, never a silently shortened path: the kernel
// counts it (audit slot 15) and fold_episode_audit aborts the run.
inline constexpr int max_episodes_per_step = 10000;

// Slots of the episode-audit device buffer: 0..4 net dPt, dPx, dPy, dPz, dL;
// 5..9 gross |dPt|..|dL| (scattering AND absorption channels); 10 scattering
// events; 11 episodes (sampling AND diffusion); 12 max episodes of any one
// packet (its diffusion episode included); 13 absorption events; 14 table
// evaluations with a non-finite coefficient (must stay zero: a NaN opacity
// never wins the event competition, so it would silently make the medium
// transparent); 15 packets that reached max_episodes_per_step with time left
// in the step (must stay zero: the rest of their motion was not
// transported); 16 diffusion hand-offs ([MCNX-TRP-06]), counted where the
// criterion is found to hold. A diffusion episode's exchange is tallied in
// 0..9 as one effective scattering ([MCNX-TRP-10]) but is NOT a scattering
// event: slot 10 counts performed [MCNX-INT-04] events only. 17 episodes
// whose lifted fluid u^mu is not finite (must stay zero: v^2 >= 1 or a
// non-finite velocity/metric, four_velocity_is_normalizable in
// mcnux_fluid.hxx; the episode stops before any use of u^mu). Slots are
// appended, never renumbered.
inline constexpr int episode_audit_num_slots = 18;

// Host-side fold of one pass's episode-audit buffer (defined in
// mcnux_interactions.cxx, the accumulators' owner): ACCUMULATES into
// interaction_step_audit() — which only MCNuX_EpisodeDriver resets — and into
// the run-cumulative absorption count, and prints the pass's event-count log
// line under the caller's label. Aborts if slot 17, 14 or 15 is nonzero.
// Call after the kernels are synchronized.
void fold_episode_audit(const amrex::Gpu::DeviceVector<double> &audit_dev,
                        const char *who);

// Host-side fold of one pass's escape buffer (escape_num_slots) into the
// run-cumulative tally ([MCNX-GPU-05]; defined in mcnux_escape.cxx). Escapes
// deposit nothing and never join the ledger audit (the mcnux_escape.hxx
// storage-surface decision).
void fold_escape_tally(const amrex::Gpu::DeviceVector<double> &esc_dev);

// Tally an escaped packet per species, then remove it: tally strictly BEFORE
// make_invalid, so nothing is ever silently dropped inside Redistribute(). p
// is the FINAL momentum, x_inside the last in-domain position, where the
// metric of the upper-index null-closure p^t is gathered (the
// mcnux_escape.hxx energy-anchor convention).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
tally_and_remove_escape(const PacketTileData &ptd, const long ip,
                        const VertexMetricGather &gather,
                        const double x_inside[3], const double p[3],
                        double *const esc_ptr) noexcept {
  const MetricSnapshot m = gather(x_inside[0], x_inside[1], x_inside[2]);
  const InverseSpatialMetric gu = spatial_metric_inverse(m.g);
  const double pt_up = p_t_closure(p[0], p[1], p[2], gu, m.alpha);
  const int sidx = ptd.idata(IntIdx::species)[ip];
  const double N = ptd.rdata(PIdx::w)[ip];
  amrex::Gpu::Atomic::AddNoRet(
      &esc_ptr[escape_slot(sidx, escape_channel_count)], 1.0);
  amrex::Gpu::Atomic::AddNoRet(
      &esc_ptr[escape_slot(sidx, escape_channel_number)], N);
  amrex::Gpu::Atomic::AddNoRet(
      &esc_ptr[escape_slot(sidx, escape_channel_energy)], N * pt_up);
  amrex::particle_impl::make_invalid(ptd.m_idcpu[ip]);
}

// ---------------------------------------------------------------------------
// Free streaming
// ---------------------------------------------------------------------------

struct FreeStreamAdvance {
  VertexMetricGather gather;
  double *esc_ptr; // escape_num_slots device slots
  // Excursion bound of the packet's starting box and the mover's step record
  // (excursion_num_slots device slots; never null).
  ExcursionBound xbound;
  amrex::Long *exc_ptr;

  AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
  operator()(const PacketTileData &ptd, const long ip,
             const double dt_start) const noexcept {
    double x[3] = {ptd.rdata(PIdx::x)[ip], ptd.rdata(PIdx::y)[ip],
                   ptd.rdata(PIdx::z)[ip]};
    double p[3] = {ptd.rdata(PIdx::px)[ip], ptd.rdata(PIdx::py)[ip],
                   ptd.rdata(PIdx::pz)[ip]};
    // Pre-step position: the last-in-domain metric anchor of the escape
    // energy tally (mcnux_escape.hxx convention).
    const double x0[3] = {x[0], x[1], x[2]};
    // The starting position must itself be within the bound: it anchors the
    // first gather and the escape tally. It is, for a packet that the last
    // Redistribute() or the creation loop placed in this tile; one that is
    // not has no checked position to gather at, whether or not it lies
    // outside the domain, so it is counted as a violation and left alone.
    ExcursionCheck chk =
        classify_position(xbound, x, gather.prob_lo, gather.prob_hi, gather.dx);
    if (!chk.within()) {
      record_excursion(exc_ptr, chk);
      return;
    }
    chk = geodesic_step_cellwise(gather, xbound, x, p, dt_start);
    // The end-of-step position (the last sub-step can end anywhere: on the
    // sub-step cap it takes the whole remainder).
    if (chk.within())
      chk = classify_position(xbound, x, gather.prob_lo, gather.prob_hi,
                              gather.dx);
    if (chk.outcome == Excursion::Violation)
      record_excursion(exc_ptr, chk);
    else if (chk.outcome == Excursion::Escape ||
             outside_domain(x, gather.prob_lo, gather.prob_hi))
      tally_and_remove_escape(ptd, ip, gather, x0, p, esc_ptr);
    ptd.rdata(PIdx::x)[ip] = x[0];
    ptd.rdata(PIdx::y)[ip] = x[1];
    ptd.rdata(PIdx::z)[ip] = x[2];
    ptd.rdata(PIdx::px)[ip] = p[0];
    ptd.rdata(PIdx::py)[ip] = p[1];
    ptd.rdata(PIdx::pz)[ip] = p[2];
  }
};

// ---------------------------------------------------------------------------
// Sampling episodes
// ---------------------------------------------------------------------------

// The opacities of one sampling episode, code units, as the two
// interaction_time draws of EpisodeAdvance consume them.
struct EpisodeCoefficients {
  double kappa_a_samp, kappa_s_samp;
  // A table evaluation returned a kappa_a, kappa_s or eta that is not finite.
  // The caller counts it into audit slot 14, which aborts the run.
  bool nonfinite;
};

// The coefficient step of an episode ([MCNX-INT-05]): ONE evaluation of the
// source-agnostic interface at the episode cell's fluid state, lookup energy
// in MeV, opacities cm^-1 -> code via the pinned wrapper (never a retyped
// literal). nu_code is the fluid-frame energy in code units; trp_dt_c the
// cell light-crossing time of [MCNX-TRP-04].
//
// Trapped-regime relabeling ([MCNX-TRP-02], event-sampling law substitution
// point): with trapped_scheme = "relabeled", alpha per (cell, species, energy
// bin) is the [MCNX-TRP-04] selection rule on the UNPRIMED code-unit kappa_a
// (or the fixed-alpha override), and the primed pair is what is returned. It
// feeds the two interaction_time draws and NOTHING else: the RNG draw sites
// are scheme-independent (the [MCNX-TRP-05] alpha = 1 bitwise obligation),
// and every deposit, audit, and tally keeps the actual fired event's
// quantities. On the default explicit branch the returned pair is a bitwise
// copy of the converted interface values (zero FP ops).
//
// The only caller in production is EpisodeAdvance; selftest rows 199..203
// (mcnux_selftest_provenance.cxx) call it at pinned points.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE EpisodeCoefficients
episode_coefficients(const CoefficientSource src,
                     const AnalyticOpacityParams &ap,
                     const RangedTableCoefficients &table_eval, const Species s,
                     const double nu_code, const FluidState &state,
                     const TrpParams &trp, const double trp_dt_c) noexcept {
  const Coefficients co = evaluate_coefficients(
      src, ap, table_eval, s, fluid_frame_energy_MeV(nu_code), state);
  const bool nonfinite =
      src == CoefficientSource::Table &&
      (!std::isfinite(co.kappa_a) || !std::isfinite(co.kappa_s) ||
       !std::isfinite(co.eta));
  const double kappa_s_code = opacity_cgs_to_code(co.kappa_s);
  const double kappa_a_code = opacity_cgs_to_code(co.kappa_a);

  double kappa_a_samp = kappa_a_code;
  double kappa_s_samp = kappa_s_code;
  if (trp.relabeled) {
    const double alpha = effective_alpha(trp, kappa_a_code, trp_dt_c);
    // Map by NAME (RelabeledCoefficients field order differs from
    // Coefficients); the eta slot is unused in the sampling law.
    const RelabeledCoefficients rc =
        relabel(0.0, kappa_a_code, kappa_s_code, alpha);
    kappa_a_samp = rc.kappa_a_p;
    kappa_s_samp = rc.kappa_s_p;
  }
  return {kappa_a_samp, kappa_s_samp, nonfinite};
}

struct EpisodeAdvance {
  // Both gathers of the episode: the trilinear vertex metric ([MCNX-GEO-03])
  // and the one-cell fluid state ([MCNX-INT-05]), of the packet's box.
  VertexMetricGather mgather;
  CellFluidGather fgather;
  SourceViews views;
  // Coefficient source and trapped-regime scheme, captured once per step.
  CoefficientSource src;
  AnalyticOpacityParams ap;
  TrpParams trp;
  RangedTableCoefficients table_eval;
  std::uint64_t S;   // RNG seed
  double dV;         // coordinate cell volume (code units, NEVER cgs)
  double dt_step;    // FULL transport step: the deposit normalization only
  double trp_dt_c;   // cell light-crossing time min_d dx_d ([MCNX-TRP-04])
  // Diffusion-regime threshold of [MCNX-TRP-06] (MCNuX::tau_diff, > 0).
  // Placed between two members of other types on purpose: a construction
  // site that omits it does not compile, where a trailing member would be
  // silently 0 and send every scattering into the diffusion regime.
  double tau_diff;
  double *audit_ptr; // episode_audit_num_slots device slots
  double *esc_ptr;   // escape_num_slots device slots
  double *sb_ptr;    // stats-scatterbox slots, or null (no statistics)
  // Per-packet event log (mcnux_eventlog.hxx), off when its row pointer is
  // null. Every construction site must pass it: an omitted trailing member
  // is silently null and drops that pass's episodes from the log.
  EventLogSink ev;
  // Excursion bound of the packet's starting box and the mover's step record
  // (excursion_num_slots device slots; never null).
  ExcursionBound xbound;
  amrex::Long *exc_ptr;

  AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
  operator()(const PacketTileData &ptd, const long ip,
             const double dt_start) const noexcept {
    double x[3] = {ptd.rdata(PIdx::x)[ip], ptd.rdata(PIdx::y)[ip],
                   ptd.rdata(PIdx::z)[ip]};
    double p[3] = {ptd.rdata(PIdx::px)[ip], ptd.rdata(PIdx::py)[ip],
                   ptd.rdata(PIdx::pz)[ip]};
    const double N = ptd.rdata(PIdx::w)[ip]; // weight: NEVER changed here
    const Species s = static_cast<Species>(ptd.idata(IntIdx::species)[ip]);
    // The per-packet draw key: the REPACKED logical key of packet_rng_key
    // (bit 63 provably clear), NEVER the raw idcpu word (the
    // mcnux_emission.hxx rationale).
    const std::uint64_t q = packet_rng_key(
        std::uint64_t(amrex::particle_impl::unpack_id(ptd.m_idcpu[ip])),
        std::uint64_t(amrex::particle_impl::unpack_cpu(ptd.m_idcpu[ip])));

    // Excursion bound ([MCNX-GPU-05]): the outcome that ended the loop, if a
    // checked position or cell lay beyond the bound. The starting position
    // must itself be within it (see FreeStreamAdvance): it is the first
    // escape-tally anchor.
    ExcursionCheck exc =
        classify_position(xbound, x, mgather.prob_lo, mgather.prob_hi,
                          mgather.dx);
    if (!exc.within()) {
      record_excursion(exc_ptr, exc);
      return;
    }

    double dt_rem = dt_start;
    // Last-in-domain position anchor of the escape energy tally
    // (mcnux_escape.hxx convention): refreshed at every episode start
    // while the packet is still inside the domain, so an escaping
    // packet's p^t is evaluated on a metric gather that never leaves
    // the domain.
    double x_last_inside[3] = {x[0], x[1], x[2]};
    // Set when the episode cell lies outside the domain although x does not
    // (see the domain-exit test in the loop).
    bool left_domain = false;
    // Loop-local per-packet scattering-event counter of the
    // stats-scatterbox benchmark (a plain register, no per-packet storage
    // and no new counter surface; integer-only on the default path).
    int n_scat = 0;
    // Set when the step was finished by a diffusion episode ([MCNX-TRP-06]).
    bool diffused = false;
    int it = 0;
    for (; it < max_episodes_per_step && dt_rem > 0.0; ++it) {
      // The episode-start position, before the metric gather below and
      // before it can become the escape-tally anchor.
      exc = classify_position(xbound, x, mgather.prob_lo, mgather.prob_hi,
                              mgather.dx);
      if (!exc.within())
        break;
      if (!outside_domain(x, mgather.prob_lo, mgather.prob_hi)) {
        x_last_inside[0] = x[0];
        x_last_inside[1] = x[1];
        x_last_inside[2] = x[2];
      }
      // (1) Freeze the episode kinematics at the current position:
      // metric snapshot, null-closure p^t, coordinate velocity,
      // containing cell, fluid state, Valencia u^mu, fluid-frame energy
      // nu (all held fixed below). The geodesic RHS supplies the FROZEN
      // dx^i/dt of the cell-exit bound ([MCNX-GEO-01]; its pt member is
      // the same closure as pt_up).
      const MetricSnapshot ms = mgather(x[0], x[1], x[2]);
      const InverseSpatialMetric gu = spatial_metric_inverse(ms.g);
      const double pt_up = p_t_closure(p[0], p[1], p[2], gu, ms.alpha);
      const GeodesicRhs rhs = geodesic_rhs(ms, p);

      // Episode cell: the half-open anchor of CellFluidGather, with a
      // direction-aware entry adjustment. Two roundoff configurations of
      // the bare anchor cannot make progress or even move backwards:
      // (a) a packet BITWISE on its cell's lower face moving toward -d is
      // ENTERING the lower neighbor, but the anchor re-assigns it to the
      // cell it just left, whose exit time along -d is exactly 0 — an
      // infinite dt = 0 CellExit loop (exact face landings are routine on
      // flat metrics with binary-exact grids); (b) a packet a few ulps
      // BELOW a face (the floor ratio rounds the tiny offset away, so the
      // anchor still names the upper cell) gets a NEGATIVE exit candidate
      // and ping-pongs across the face with shrinking amplitude — dozens
      // of wasted episodes per crossing (observed at the x = 0 faces).
      // Cell-exit tracking is implementation freedom
      // (neutrino-matter-interactions.md, Implementation freedom); the
      // documented choice here is that a packet at-or-below its anchored
      // cell's lower face while moving toward -d belongs to the LOWER
      // neighbor — its coefficients, deposit target, and exit faces are
      // that cell's, and the exit candidate is strictly positive. The
      // pure dt_to_cell_exit convention (selftest row 144) is untouched —
      // the driver simply never feeds it a stuck configuration.
      int ic[3];
      fgather.containing_cell(x[0], x[1], x[2], ic);
      double face_lo[3], face_hi[3];
      for (int d = 0; d < 3; ++d) {
        face_lo[d] = fgather.prob_lo[d] + ic[d] * fgather.dx[d];
        if (x[d] <= face_lo[d] && rhs.dxdt[d] < 0.0) {
          --ic[d];
          face_lo[d] -= fgather.dx[d];
        }
        face_hi[d] = face_lo[d] + fgather.dx[d];
      }

      // Domain exit ([MCNX-GPU-05]) of a packet that outside_domain(x) still
      // calls inside: its episode cell is a ghost cell. Two ways to get here:
      // x bitwise on prob_lo and moving out (routine: the exit overshoot
      // rounds away there, and a step can end on the face), and x one ulp
      // below prob_hi, where containing_cell rounds up (unless moving toward
      // -d; a packet with zero velocity along d also counts as escaped).
      // Tested on the cell center, half a cell away from any roundoff, and
      // against the DOMAIN, never the box: a ghost cell of a neighbouring box
      // is not an exit.
      const double cell_mid[3] = {fgather.cell_center(ic[0], 0),
                                  fgather.cell_center(ic[1], 1),
                                  fgather.cell_center(ic[2], 2)};
      if (outside_domain(cell_mid, mgather.prob_lo, mgather.prob_hi)) {
        left_domain = true;
        break;
      }

      // The episode cell after the entry adjustment: the fluid read and the
      // deposits below index it. After the domain-exit test, which keeps
      // precedence.
      exc = classify_cell(xbound, ic, mgather.prob_lo, mgather.prob_hi,
                          mgather.dx);
      if (!exc.within())
        break;

      // (2) [MCNX-INT-06]: e increments by 1 at EVERY episode start
      // (step start, post-scatter, cell crossing; creation left e = 0,
      // so the first episode uses e = 1). Placed after the domain-exit test:
      // a packet that has left starts no episode and consumes no draw.
      const std::uint32_t e =
          static_cast<std::uint32_t>(++ptd.idata(IntIdx::event_counter)[ip]);

      const FluidSample fs = fgather.at_cell(ic);
      double u4[4];
      valencia_four_velocity(ms.alpha, ms.beta, ms.g, fs.vel, u4);
      // u^mu normalization check at consumption (mcnux_fluid.hxx): a lift
      // that is not finite stops the packet here, before the fluid-frame
      // energy, the coefficients, any draw, deposit or log row. Counted,
      // fatal in fold_episode_audit.
      if (!four_velocity_is_normalizable(u4)) {
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[17], 1.0);
        break;
      }
      const double nu_code =
          fluid_frame_energy(ms.alpha, ms.beta, p, pt_up, u4);

      // (3) Coefficients ONLY via the source-agnostic interface at the
      // cell fluid state ([MCNX-INT-05]), primed when the relabeled scheme
      // is selected: episode_coefficients() above, called once per episode.
      // A non-finite table coefficient is fatal (fold_episode_audit).
      const EpisodeCoefficients ec = episode_coefficients(
          src, ap, table_eval, s, nu_code, fs.state, trp, trp_dt_c);
      if (ec.nonfinite)
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[14], 1.0);

      // (4) [MCNX-INT-06]: both channel draws ALWAYS consumed; the
      // cell-exit bound uses the FROZEN episode-start coordinate velocity
      // and the episode cell's faces from above.
      const EpisodeUniforms eu = episode_uniforms(S, q, e);
      const double dt_s =
          interaction_time(eu.u_s, pt_up, ec.kappa_s_samp, nu_code);
      const double dt_a =
          interaction_time(eu.u_a, pt_up, ec.kappa_a_samp, nu_code);
      // The exit bound is inflated by a few ulps (an implementation-
      // freedom choice like the entry adjustment above): the RK4 segment
      // of an exactly-computed dt_exit can land roundoff-SHORT of the
      // face, and the follow-up micro-episodes then crawl the boundary
      // one ulp at a time (dozens of wasted draws per crossing; a
      // half-ulp round-to-even tie would even stall until the episode
      // cap). Inflating by 4 eps makes a crossing episode land in (or
      // bitwise on) the entered cell in one go; the perturbation is far
      // below every physical tolerance and the competition stays exact.
      // The factor is cell_exit_inflate (mcnux_interactions.hxx), which the
      // event-log audit's cell-face tolerance is built from.
      const double dt_exit =
          dt_to_cell_exit_faces(x, rhs.dxdt, face_lo, face_hi) *
          cell_exit_inflate;

      // (5) The [MCNX-INT-02] competition. The remainder it sees is kept for
      // the event log: dt_rem is decremented below, before the log sites, and
      // dt_rem + dt_event does not restore it bitwise.
      const double dt_rem_start = dt_rem;
      const EpisodeOutcome out = compete_episode(dt_s, dt_a, dt_exit, dt_rem);

      // (6) Advance the geodesic over the episode segment. The RK4 stages
      // gather on the unpinned anchor, so each stage position is checked
      // before it is read (CheckedVertexGather); a segment with a stage
      // beyond the bound is discarded whole — nothing applied, nothing
      // deposited — and ends the loop.
      {
        const double x_seg[3] = {x[0], x[1], x[2]};
        const double p_seg[3] = {p[0], p[1], p[2]};
        ExcursionCheck stage{};
        const CheckedVertexGather checked{
            &mgather, xbound, {x[0], x[1], x[2]}, &stage};
        geodesic_step(checked, x, p, out.dt_event);
        if (!stage.within()) {
          for (int d = 0; d < 3; ++d) {
            x[d] = x_seg[d];
            p[d] = p_seg[d];
          }
          exc = stage;
          break;
        }
      }
      dt_rem -= out.dt_event;
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[11], 1.0); // episode count

      // Event log: one row per episode, appended where the episode ends
      // (the five sites below). Rows carry the uniforms held in eu/su and
      // the four competition inputs held above — no draw and no arithmetic
      // is made for the log.
      const auto log_eventless = [&](const int kind) noexcept {
        ev.append(make_event_row(q, e, kind, eu.u_s, eu.u_a, event_undrawn,
                                 event_undrawn, event_undrawn,
                                 static_cast<int>(s), N,
                                 fluid_frame_energy_MeV(nu_code), out.dt_event,
                                 x, p, pt_up, 0.0, 0.0, dt_rem_start, dt_exit,
                                 dt_s, dt_a));
      };

      // Domain exit ([MCNX-GPU-05]): a packet that has left takes part in no
      // further event. This precedes the event branches because the inflated
      // exit time lets an event win the competition with x already across the
      // face; [MCNX-INT-02] fires an event only before the exit.
      if (outside_domain(x, mgather.prob_lo, mgather.prob_hi)) {
        if (ev.on())
          log_eventless(event_kind_escape);
        break;
      }

      // (7) Branch on the outcome.
      if (out.kind == EpisodeEnd::StepEnd) {
        if (ev.on())
          log_eventless(event_kind_step_end);
        break;
      }
      if (out.kind == EpisodeEnd::CellExit) {
        if (ev.on())
          log_eventless(event_kind_cell_exit);
        continue; // new episode, undrawn remainder discarded
      }
      if (out.kind == EpisodeEnd::Absorb) {
        // Absorption ([MCNX-INT-03]): deposit the packet's FULL content
        // (-N p^t, -N p_i, -l_s N via absorption_delta — no weight decay,
        // the packet dies whole) into the EPISODE cell with the identical
        // (dV, dt) pair, mirror the pre-negation delta into the audit,
        // then remove the packet: make_invalid clears the idcpu validity
        // bit and the caller's unconditional Redistribute() compacts the
        // slot away ([MCNX-GPU-04]: the id VALUE is retired — NextID()
        // never rewinds, so it is never reissued). p[0..2] are the
        // event-time momenta with the FROZEN episode p^t (the
        // frozen-kinematics convention). Both channel draws were already
        // consumed above, so the [MCNX-INT-06] trace stays exact.
        const LedgerDelta d = absorption_delta(s, N, pt_up, p[0], p[1], p[2]);
        deposit_delta(views, ic[0], ic[1], ic[2], d, dV, dt_step);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[0], d.dPt);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[1], d.dPx);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[2], d.dPy);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[3], d.dPz);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[4], d.dL);
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[5], detail::cabs(d.dPt));
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[6], detail::cabs(d.dPx));
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[7], detail::cabs(d.dPy));
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[8], detail::cabs(d.dPz));
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[9], detail::cabs(d.dL));
        amrex::Gpu::Atomic::AddNoRet(&audit_ptr[13], 1.0); // absorb count
        if (ev.on())
          log_eventless(event_kind_absorb);
        amrex::particle_impl::make_invalid(ptd.m_idcpu[ip]);
        break;
      }

      // Scatter ([MCNX-INT-04]): the direction pair (k = 2, 3) is
      // consumed ONLY on this branch; the redraw uses the FROZEN
      // episode-start tetrad/metric/nu. p_in is the packet's p_i at
      // event time (post-segment) with the frozen episode p^t.
      const ScatterUniforms su = scatter_uniforms(S, q, e);
      ++n_scat;
      if (sb_ptr != nullptr) {
        // Per-event isotropy accumulation of the stats-scatterbox
        // benchmark ([MCNX-INT-04]): recompute the draw-map values
        // cos theta = 2 u1 - 1 and phi = 2 pi u2 right at the draw site
        // (the mcnux_emission.cxx recomputation idiom — no new draws, no
        // new pure functions; scatter_redraw below consumes the SAME
        // uniforms).
        amrex::Gpu::Atomic::AddNoRet(&sb_ptr[3], 2.0 * su.u1 - 1.0);
        amrex::Gpu::Atomic::AddNoRet(&sb_ptr[4], 2.0 * detail::pi * su.u2);
      }
      const Tetrad tet = build_tetrad(ms.alpha, ms.beta, ms.g, u4);
      const SpacetimeMetric gm =
          spacetime_metric_from_adm(ms.alpha, ms.beta, ms.g);
      const CoordinateMomentum p_out =
          scatter_redraw(tet, gm, nu_code, su.u1, su.u2);

      // Ledger: the pre-negation scattering delta, deposited into the
      // EPISODE cell with the code-unit (dV, dt) pair; the audit uses the
      // IDENTICAL delta and pair ([MCNX-HYD-05] pairing).
      const LedgerDelta d = scattering_delta(
          N, pt_up, p[0], p[1], p[2], p_out.pt, p_out.px, p_out.py, p_out.pz);
      p[0] = p_out.px;
      p[1] = p_out.py;
      p[2] = p_out.pz;
      if (ev.on()) {
        // Elasticity and null identity of the outgoing momentum
        // (neutrino-matter-interactions.md, Verification, "Elasticity"),
        // both relative, with the episode's frozen metric and u^mu: nu
        // recomputed from p_out against the incoming nu, and the null
        // closure p^t of p_out's spatial part against p_out.pt.
        const double nu_back =
            fluid_frame_energy(ms.alpha, ms.beta, p, p_out.pt, u4);
        const double pt_closed = p_t_closure(p[0], p[1], p[2], gu, ms.alpha);
        ev.append(make_event_row(
            q, e, event_kind_scatter, eu.u_s, eu.u_a, su.u1, su.u2,
            event_undrawn, static_cast<int>(s), N,
            fluid_frame_energy_MeV(nu_code), out.dt_event, x, p, p_out.pt,
            detail::cabs(nu_back - nu_code) / nu_code,
            detail::cabs(pt_closed - p_out.pt) / p_out.pt, dt_rem_start,
            dt_exit, dt_s, dt_a));
      }
      deposit_delta(views, ic[0], ic[1], ic[2], d, dV, dt_step);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[0], d.dPt);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[1], d.dPx);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[2], d.dPy);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[3], d.dPz);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[4], d.dL);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[5], detail::cabs(d.dPt));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[6], detail::cabs(d.dPx));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[7], detail::cabs(d.dPy));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[8], detail::cabs(d.dPz));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[9], detail::cabs(d.dL));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[10], 1.0); // scatter count

      // Diffusion-regime entry ([MCNX-TRP-06]): after EVERY performed
      // scattering, in the cell where it occurred, over the time left in the
      // step: kappa_s' Dt'_rem > tau_diff with Dt'_rem = Dt_rem / u^t
      // (diffusion_criterion, mcnux_trp.hxx). kappa_s' is the episode's
      // ACTIVE scattering opacity at the packet's nu (relabeled when
      // selected — the very value the scattering time was drawn from); the
      // elastic scattering left nu unchanged. dt_rem is already the
      // post-scatter remainder. The decision consumes no draw.
      if (!diffusion_criterion(ec.kappa_s_samp, dt_rem, u4[0], tau_diff))
        continue; // a new sampling episode follows ([MCNX-INT-02])

      // The post-scatter sampling episode does not begin: the step is
      // finished by exactly ONE diffusion episode over dt_rem, with the
      // scattering cell's coefficients, u^mu, tetrad and metric pinned.
      //
      // The scatter point is where the next sampling episode would have
      // started, so it gets that episode-start's check: beyond the bound the
      // loop ends here exactly as it would have ended there (no episode, no
      // draw). It is inside the domain (the domain-exit test after the
      // segment) and becomes the escape-tally anchor, as at an episode start.
      exc = classify_position(xbound, x, mgather.prob_lo, mgather.prob_hi,
                              mgather.dx);
      if (!exc.within())
        break;
      x_last_inside[0] = x[0];
      x_last_inside[1] = x[1];
      x_last_inside[2] = x[2];
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[16], 1.0); // hand-off count
      diffused = true;

      // The momentum the packet enters the episode with: the triggering
      // scattering's outgoing momentum and its own p^t (the READING TAKEN of
      // mcnux_diffusion.hxx). Saved before the legs, which overwrite p.
      const double pt_in = p_out.pt;
      const double p_in[3] = {p[0], p[1], p[2]};

      // [MCNX-TRP-07]: e + 1, then five draws k = 0..4, unconditionally and
      // in both branches. diffusion_uniforms OWNS the counter increment; the
      // loop-top increment is never reached again for this packet's step.
      const DiffusionUniforms du =
          diffusion_uniforms(S, q, ptd.idata(IntIdx::event_counter)[ip]);

      // [MCNX-TRP-08]: the displacement over the same fluid-frame remainder
      // the criterion saw. Every later branch is on d.atom, never on
      // f_free == 1.
      const DiffusionDisplacement dd = diffusion_displacement(
          du.P, ec.kappa_s_samp, diffusion_fluid_remainder(dt_rem, u4[0]));

      // [MCNX-TRP-09]: advection leg, then free-streaming leg along n_f,
      // over the COORDINATE remainder; each position is classified against
      // the excursion bound before anything is gathered there. On an Escape
      // or Violation outcome x and p are partially advanced: only the tail
      // below consumes them.
      const DiffusionLegs legs =
          diffusion_legs(mgather, xbound, x, p, u4, tet, gm, nu_code,
                         dd.f_free, dd.atom, du.u1, du.u2, dt_rem);

      // [MCNX-TRP-10]: outgoing momentum about n_f on the pinned tetrad, and
      // the exchange N (p_out - p_in) as ONE effective scattering. The
      // redrawn p_out is the packet's final momentum on every path (the legs
      // write p only when a free leg is taken); weight and species are
      // untouched. There is no absorption channel and the packet is never
      // removed by the episode itself.
      const DiffusionExchange xch = diffusion_momentum_exchange(
          tet, gm, nu_code, legs.n_f, dd.f_free, dd.atom, du.r, du.u_phi, N,
          pt_in, p_in);
      p[0] = xch.p_out.px;
      p[1] = xch.p_out.py;
      p[2] = xch.p_out.pz;

      // Ledger: deposited into the SCATTERING cell (already checked above)
      // with the identical (dV, dt) pair, mirrored into the audit exactly as
      // a discrete scattering is — also when the legs left the domain: the
      // exchange happened in the cell, the escape tally takes the packet as
      // it leaves. Slot 10 is not incremented (no [MCNX-INT-04] event).
      deposit_delta(views, ic[0], ic[1], ic[2], xch.delta, dV, dt_step);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[0], xch.delta.dPt);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[1], xch.delta.dPx);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[2], xch.delta.dPy);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[3], xch.delta.dPz);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[4], xch.delta.dL);
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[5], detail::cabs(xch.delta.dPt));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[6], detail::cabs(xch.delta.dPx));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[7], detail::cabs(xch.delta.dPy));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[8], detail::cabs(xch.delta.dPz));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[9], detail::cabs(xch.delta.dL));
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[11], 1.0); // episode count

      if (ev.on()) {
        // Same two residuals as the scatter row, of the redrawn momentum
        // against the pinned scattering-cell metric and u^mu.
        const double nu_back =
            fluid_frame_energy(ms.alpha, ms.beta, p, xch.p_out.pt, u4);
        const double pt_closed = p_t_closure(p[0], p[1], p[2], gu, ms.alpha);
        ev.append(make_diffusion_row(
            q, du.e, du.P, du.u1, du.u2, du.r, du.u_phi, static_cast<int>(s),
            N, fluid_frame_energy_MeV(nu_code), dt_rem, x, p, xch.p_out.pt,
            detail::cabs(nu_back - nu_code) / nu_code,
            detail::cabs(pt_closed - xch.p_out.pt) / xch.p_out.pt, legs.t_adv,
            legs.t_free, dd.f_free, dd.atom, xch.cos_theta2));
      }

      // The episode consumed all remaining step time. Its excursion outcome
      // and domain exit go to the tail: a violation is recorded there, an
      // exit is tallied and removed there (no separate escape row).
      exc = legs.check;
      left_domain = left_domain || legs.left_domain;
      dt_rem = 0.0;
      break;
    }

    // it + 1 sampling episodes (every break above leaves `it` at the index of
    // the last one), plus the diffusion episode if one finished the step.
    amrex::Gpu::Atomic::Max(&audit_ptr[12],
                            double(it + 1 + (diffused ? 1 : 0)));

    // Episode cap reached with time left in the step: the loop ended on its
    // bound, not on a [MCNX-INT-02] ending (every break above leaves
    // it < max_episodes_per_step). Counted here, fatal in fold_episode_audit.
    // Slot 12 cannot serve: it records it + 1, so a packet that legitimately
    // ends on its last allowed episode reads the same there.
    if (it == max_episodes_per_step && dt_rem > 0.0)
      amrex::Gpu::Atomic::AddNoRet(&audit_ptr[15], 1.0);

    // Fold this packet's per-step scattering statistics into the gated
    // step buffer (Sum k, Sum k^2, packets sampled): the [MCNX-INT-02]
    // Poisson observable of the stats-scatterbox benchmark. Runs for
    // every packet that entered the episode loop, whatever ended it.
    if (sb_ptr != nullptr) {
      const double k = double(n_scat);
      amrex::Gpu::Atomic::AddNoRet(&sb_ptr[0], k);
      amrex::Gpu::Atomic::AddNoRet(&sb_ptr[1], k * k);
      amrex::Gpu::Atomic::AddNoRet(&sb_ptr[2], 1.0);
    }

    // Excursion bound ([MCNX-GPU-05]): the end-of-step position of a packet
    // that is still alive and that no check above has stopped; then the
    // outcome. A violation is counted here, once per packet (the caller's
    // fold aborts the run); the packet is neither removed nor tallied.
    const bool alive = (ptd.m_idcpu[ip] >> 63) != 0;
    if (alive && exc.within())
      exc = classify_position(xbound, x, mgather.prob_lo, mgather.prob_hi,
                              mgather.dx);
    if (exc.outcome == Excursion::Violation)
      record_excursion(exc_ptr, exc);
    else if (exc.outcome == Excursion::Escape)
      left_domain = true;

    // Escape check ([MCNX-GPU-05]), with the last-in-domain metric anchor for
    // p^t: the only tally site, for both domain exits of the loop. Skipped for
    // packets the Absorb branch already invalidated (their validity bit is
    // clear); the caller's Redistribute() compacts both removal routes alike.
    if (alive && exc.outcome != Excursion::Violation &&
        (left_domain || outside_domain(x, mgather.prob_lo, mgather.prob_hi)))
      tally_and_remove_escape(ptd, ip, mgather, x_last_inside, p, esc_ptr);

    ptd.rdata(PIdx::x)[ip] = x[0];
    ptd.rdata(PIdx::y)[ip] = x[1];
    ptd.rdata(PIdx::z)[ip] = x[2];
    ptd.rdata(PIdx::px)[ip] = p[0];
    ptd.rdata(PIdx::py)[ip] = p[1];
    ptd.rdata(PIdx::pz)[ip] = p[2];
  }
};

static_assert(std::is_trivially_copyable_v<FreeStreamAdvance> &&
                  std::is_trivially_copyable_v<EpisodeAdvance>,
              "[MCNX-GPU-02] the advance functors are captured by value into "
              "packet kernels and must be trivially copyable");

} // namespace MCNuX

#endif // MCNUX_ADVANCE_HXX
