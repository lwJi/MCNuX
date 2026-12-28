// The runtime episode driver of specs/neutrino-matter-interactions.md
// [MCNX-INT-01/02/03/04/05/06]: per packet and per transport step, a
// sequence of sampling episodes — interaction-time draws against the
// cell-exit time and the step remainder — with elastic scattering applied at
// fixed fluid-frame energy nu through the pinned tetrad transform,
// absorption removing the packet whole, every event's momentum/lepton
// exchange deposited into the episode cell ([MCNX-HYD-02] via the shared C2
// helper), and the identical pre-negation deltas accumulated into the
// per-step event-side audit ([MCNX-HYD-05]).
//
// All episode math is the already-verified pure functions of
// mcnux_interactions.hxx / mcnux_tetrad.hxx / mcnux_fluid.hxx /
// mcnux_geodesic.hxx — this file is glue: it calls, never re-derives.
//
// Scheduling (MCNuX/schedule.ccl): MCNuX_EpisodeDriver runs IN
// MCNuX_TransportStep AFTER MCNuX_ZeroSourceTerms BEFORE
// MCNuX_AddToSourceTerms — the MCNuX_GeodesicPush slot; when
// enable_interactions is set the plain push is NOT scheduled (its condition
// carries && !enable_interactions), so the two never double-push the same
// packets. The driver subsumes the push: every packet advances by exactly
// cctk_delta_time of coordinate time across its episode segments
// (geodesic_step per segment, [MCNX-GEO-01/04]).
//
// Spec-normative deviations preserved (neutrino-matter-interactions.md,
// Open questions — spec text normative per specs/README.md):
//   * Per-cell episodes: a NEW episode (fresh draws, e incremented) begins
//     at every cell crossing; the undrawn remainder is discarded.
//   * Frozen episode kinematics: p^t, nu, the opacities, the tetrad, and the
//     coordinate velocity dx^i/dt are evaluated ONCE at episode start and
//     held fixed for the episode (the segment advance itself is the RK4
//     geodesic_step, which re-gathers per stage as [MCNX-GEO-03] requires).
//   * Ties resolve to scattering (structural inside compete_episode).
//
// The episodes of a packet end where it leaves the outer domain
// ([MCNX-GPU-05]): it is tallied as an escape there and takes part in no
// event, and makes no deposit, in the ghost cells behind the face.
//
// Absorption ([MCNX-INT-03]): an Absorb outcome deposits the packet's FULL
// content (absorption_delta — no weight decay, the packet dies whole) and
// removes the packet: make_invalid clears the idcpu validity bit and the
// unconditional per-patch Redistribute() after the tile walk compacts the
// slot away. The id VALUE is retired per [MCNX-GPU-04] — AMReX's
// ParticleType::NextID() is monotonic and never rewinds, so a removed
// packet's id is never reissued (the storage slot is reused by compaction;
// the id value is what the contract covers).
//
// This file also owns MCNuX_IdContractCheck (parameter-gated by
// MCNuX::test_id_contract): the runtime [MCNX-GPU-04] id-contract guard over
// creation + removal — live logical keys pairwise distinct, ids in range,
// bit 63 of the logical key clear, no retired key ever reappears.

#include "mcnux_gather.hxx" // includes <carpetx.hxx>

#include "mcnux_advance.hxx"
#include "mcnux_clamp.hxx"
#include "mcnux_coefficients.hxx"
#include "mcnux_deposit.hxx"
#include "mcnux_emission.hxx" // packet_rng_key
#include "mcnux_escape.hxx"
#include "mcnux_eventlog.hxx"
#include "mcnux_fluid.hxx"
#include "mcnux_geodesic.hxx"
#include "mcnux_interactions.hxx"
#include "mcnux_particles.hxx"
#include "mcnux_srcterms.hxx"
#include "mcnux_stats.hxx"
#include "mcnux_stats_beam.hxx"
#include "mcnux_stats_emission.hxx" // sigma_isotropy_* (scatterbox reuse)
#include "mcnux_stats_scatterbox.hxx"
#include "mcnux_stats_writer.hxx"
#include "mcnux_table_range.hxx"
#include "mcnux_table_residency.hxx"
#include "mcnux_tetrad.hxx"
#include "mcnux_trp.hxx"
#include "mcnux_units.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Particle.H>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <set>
#include <vector>

namespace MCNuX {

namespace {

// The per-step event-side audit accumulator behind interaction_step_audit()
// (the g_emission_audit pattern of mcnux_emission.cxx; the two contributors
// own their accumulators independently).
LedgerAudit g_interaction_audit{};

// Run-cumulative absorption-event count (the escape_run_tally() mechanism:
// per-step += at the audit fold below, never reset). Consumer:
// MCNuX_StatsBeam's exact count-closure row — with a single-species
// pure-absorber beam the single scalar is the whole absorbed tally.
double g_absorbed_run_count = 0.0;

// Run-cumulative scattering-statistics accumulator of the stats-scatterbox
// benchmark (the g_absorbed_run_count mechanism above: per-step += at the
// fold below, never reset; populated only under test_stats_scatterbox).
// Slot layout: 0 Sum k (scattering events, k the per-packet count),
// 1 Sum k^2, 2 packets sampled, 3 Sum cos theta, 4 Sum phi (per-event
// post-scatter draw values). Consumer: MCNuX_StatsScatterbox below.
constexpr int scatterbox_num_slots = 5;
double g_scatterbox_run[scatterbox_num_slots] = {};

} // namespace

LedgerAudit &interaction_step_audit() { return g_interaction_audit; }

void fold_episode_audit(const amrex::Gpu::DeviceVector<double> &audit_dev,
                        const char *const who) {
  std::vector<double> a(episode_audit_num_slots, 0.0);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, audit_dev.begin(), audit_dev.end(),
                   a.begin());
  interaction_step_audit().accumulate(
      LedgerAudit{LedgerDelta{a[0], a[1], a[2], a[3], a[4]},
                  LedgerDelta{a[5], a[6], a[7], a[8], a[9]}});
  g_absorbed_run_count += a[13]; // run-cumulative (stats-beam)

  CCTK_VINFO("MCNuX episode %s: %ld episodes, %ld scattering events, "
             "%ld absorption events, max %ld episodes/packet (cap %d)",
             who, long(a[11]), long(a[10]), long(a[13]), long(a[12]),
             max_episodes_per_step);

  // Separate line, and only when there is something to report: the line
  // above is read back by agent_scripts/gate_paramcheck.sh.
  if (a[16] != 0.0)
    CCTK_VINFO("MCNuX diffusion %s: %ld of the %ld episodes are diffusion "
               "episodes, each finishing its packet's step after a "
               "performed scattering ([MCNX-TRP-06])",
               who, long(a[16]), long(a[11]));

  // u^mu normalization check at consumption (mcnux_fluid.hxx). First, so
  // that it wins over the errors below.
  if (a[17] != 0.0)
    CCTK_VERROR("MCNuX episode %s: %s; %ld episodes stopped", who,
                four_velocity_error_text, long(a[17]));

  if (a[14] != 0.0)
    CCTK_VERROR("MCNuX episode %s: %ld table evaluations returned a "
                "coefficient that is not finite ([MCNX-INT-05])",
                who, long(a[14]));

  // [MCNX-INT-02]: an episode ends by event, cell exit or step end, never by
  // the loop bound. A capped packet has not been transported to the end of
  // its step.
  if (a[15] != 0.0)
    CCTK_VERROR("MCNuX episode %s: %ld packets reached the per-step episode "
                "cap max_episodes_per_step = %d with time left in the step "
                "([MCNX-INT-02]); the scattering opacity is too large for "
                "the transport step",
                who, long(a[15]), max_episodes_per_step);
}

extern "C" void MCNuX_EpisodeDriver(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_EpisodeDriver;
  DECLARE_CCTK_PARAMETERS;


  // Captured once per step, host side (the mcnux_emission.cxx shape).
  // [MCNX-INT-05]: episode_coefficients() (mcnux_advance.hxx), the one
  // coefficient evaluation of an EpisodeAdvance episode, is where the
  // trapped-regime relabeling of mcnux_trp.hxx substitutes (event-sampling
  // law only, [MCNX-TRP-02]) when trapped_scheme = "relabeled"; with the
  // default explicit scheme the sampling expressions are byte-for-byte the
  // baseline.
  const CoefficientSource src = selected_coefficient_source();
  const AnalyticOpacityParams ap = analytic_params_from_parameters();
  const TrpParams trp = trp_params_from_parameters();
  // Diffusion-regime threshold ([MCNX-TRP-06]), read once per step.
  const double diff_tau = tau_diff;

  // With the table source, the run's resident tables, counting range clamps
  // into one buffer for the whole step ([MCNX-GPU-09], [MCNX-GPU-11]). With
  // the analytic source nothing is resident, and evaluate_coefficients never
  // invokes the table slot, so it keeps its null views.
  const bool table_mode = src == CoefficientSource::Table;
  amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
  const RangedTableCoefficients table_eval =
      table_mode ? resident_table_coefficients(clamps.data())
                 : RangedTableCoefficients{};

  const std::uint64_t S = static_cast<std::uint64_t>(rng_seed);
  const double dt_step = cctk_delta_time; // coordinate, code units

  const MetricGroups mgroups = metric_groups();
  const HydroGroups hgroups = hydro_groups();
  const SourceGroups sgroups = source_groups();

  // Per-step event-side audit ([MCNX-HYD-05]; slot layout at
  // episode_audit_num_slots, mcnux_advance.hxx). This driver is the ONLY
  // routine that resets interaction_step_audit(): the creation-step remainder
  // pass of MCNuX_Emission runs later in the step and accumulates into it.
  interaction_step_audit() = LedgerAudit{};
  amrex::Gpu::DeviceVector<double> audit_dev(episode_audit_num_slots, 0.0);
  double *const audit_ptr = audit_dev.data();

  // ONE step-scoped escape buffer shared by every tile's kernel
  // ([MCNX-GPU-05], mcnux_escape.hxx; the push-site precedent in
  // mcnux_geodesic.cxx — per-tile buffers would lose counts).
  amrex::Gpu::DeviceVector<double> esc_dev(escape_num_slots, 0.0);
  double *const esc_ptr = esc_dev.data();

  // Step-scoped scattering-statistics buffer of the stats-scatterbox
  // benchmark ([MCNX-INT-02]/[MCNX-INT-04], [MCNX-VER-07]; slot layout at
  // g_scatterbox_run above). The pointer is NULL unless
  // test_stats_scatterbox, and the kernel branches on the pointer, so the
  // default path performs zero additional FP operations and every
  // pre-existing benchmark's golden data stays bitwise-identical.
  amrex::Gpu::DeviceVector<double> sb_dev(
      test_stats_scatterbox ? scatterbox_num_slots : 0, 0.0);
  double *const sb_ptr = test_stats_scatterbox ? sb_dev.data() : nullptr;

  // Step-scoped per-packet event log (mcnux_eventlog.hxx; the
  // `interactions-fixedseed` benchmark). Same gating as sb_ptr: a null row
  // pointer unless test_event_log. The per-step record is emptied here and
  // only here; the creation-step remainder pass adds to it later in the step.
  reset_event_log_step();
  const int ev_capacity = test_event_log ? event_log_capacity() : 0;
  amrex::Gpu::DeviceVector<double> ev_dev(
      std::size_t(ev_capacity) * event_row_width, 0.0);
  amrex::Gpu::DeviceVector<int> ev_count_dev(1, 0);
  const EventLogSink ev_sink{test_event_log ? ev_dev.data() : nullptr,
                             ev_count_dev.data(), ev_capacity};

  // The driver hands out the mutable source-term MultiFabs through write
  // scopes held for the whole walk (mcnux_gather.hxx; this routine declares
  // no WRITES: on the two groups in schedule.ccl).
  SourceWriteScopes source_writes(sgroups, "MCNuX_EpisodeDriver");

  // The per-step packet motion bound ([MCNX-GPU-05] excursion bound,
  // mcnux_excursion.hxx).
  ExcursionGuard excursion("episode driver");

  for_each_packet_tile_raw([&](const CarpetX::level_t level, PacketContainer &,
                               const PacketIter &pti) {
    const long np = pti.numParticles();
    if (np == 0)
      return;
    const auto ptd = pti.GetParticleTile().getParticleTileData();

    // Both gathers of the episode: the trilinear vertex metric ([MCNX-GEO-03])
    // and the one-cell fluid state ([MCNX-INT-05]), built for this tile's box.
    const VertexMetricGather mgather =
        make_gather(level, mgroups, pti);
    const CellFluidGather fgather =
        make_fluid_gather(level, hgroups, pti);

    // Cell light-crossing time of the [MCNX-TRP-04] alpha selection: code
    // units with c = 1, so Dt_c = min_d dx_d. Uniform over the tile (one
    // level's geometry), computed host-side and captured by value; consumed
    // only on the relabeled branch below.
    const double trp_dt_c =
        std::min(fgather.dx[0], std::min(fgather.dx[1], fgather.dx[2]));

    // Source views of the SAME box: every group MultiFab of the level
    // shares the BoxArray/DistributionMapping the packet container's ParGDB
    // is built from, so the particle iterator's box index addresses the
    // matching grid fab (the box-index reasoning of mcnux_gather.hxx; first
    // deposit from a packet-tile walk).
    const SourceViews views = source_writes.views(level, pti.index());

    // Coordinate cell volume (code units) — the deposit/audit normalization
    // pair with dt_step ([MCNX-HYD-02]/[MCNX-HYD-05]; NEVER the cgs pair).
    const amrex::Geometry &geom = CarpetX::geometry(level);
    const double dV = geom.CellSize(0) * geom.CellSize(1) * geom.CellSize(2);

    // The per-packet episode loop is the shared EpisodeAdvance of
    // mcnux_advance.hxx; every pre-existing packet's time budget is the full
    // step.
    const EpisodeAdvance advance{mgather,  fgather, views,     src,
                                 ap,       trp,     table_eval, S,
                                 dV,       dt_step, trp_dt_c,  diff_tau,
                                 audit_ptr, esc_ptr, sb_ptr,   ev_sink,
                                 excursion.bound(level, pti.validbox()),
                                 excursion.counts()};
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(long ip) noexcept {
      advance(ptd, ip, dt_step);
    });
  });
  // Abort on a violation before anything consumes the step's packets or
  // source terms.
  excursion.fold();
  // Deposits made past a box face go to the cells that own them
  // ([MCNX-HYD-02]).
  source_writes.fold_ghosts();

  // Re-establish ownership after the step's motion (the push precedent).
  for (int patch = 0; patch < num_packet_patches(); ++patch)
    packet_population(patch).Redistribute();

  // Fold the device audit into the step accumulator reset above, and the
  // step's escapes into the run-cumulative tally ([MCNX-GPU-05]).
  fold_episode_audit(audit_dev, "driver");
  if (test_event_log)
    fold_event_log(ev_dev, ev_count_dev, audit_dev, "driver");
  fold_escape_tally(esc_dev);
  if (table_mode)
    fold_clamp_counters(clamps);

  // Fold the step's scattering statistics into the run-cumulative
  // accumulator (the stats-scatterbox benchmark; the g_absorbed_run_count
  // mechanism — never reset). Skipped entirely on the default path.
  if (test_stats_scatterbox) {
    std::vector<double> sb_host(scatterbox_num_slots, 0.0);
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, sb_dev.begin(), sb_dev.end(),
                     sb_host.begin());
    for (int i = 0; i < scatterbox_num_slots; ++i)
      g_scatterbox_run[i] += sb_host[i];
  }

  // Refresh the per-packet golden table when the synthetic fixture is the
  // population (the `interactions-fixedseed`/`absorb-smoke` benchmarks; rows
  // keyed id - 1, SIZE cross-checked inside). It runs AFTER the
  // Redistribute() above (preserve that ordering): the table is zeroed then
  // filled from live packets only, so an absorbed packet's row reverting to
  // all-zero is the built-in discrete-removal observable. Production
  // populations get their own diagnostics elsewhere (MCNuX_EmissionDiag).
  if (test_synthetic_packets)
    fill_packet_diag(mgroups, {pk_x, pk_y, pk_z, pk_px, pk_py, pk_pz, pk_pt},
                     packet_diag_size());
}

// ---------------------------------------------------------------------------
// Runtime id-contract check  [MCNX-GPU-04]
// ---------------------------------------------------------------------------
// Parameter-gated verification scaffolding (MCNuX::test_id_contract; the
// `absorb-smoke` benchmark): once per transport step, after the episode
// driver (removal) — and generically covering creation too — sample every
// live packet's id and assert the [MCNX-GPU-04] contract. A hard-abort
// guard (CCTK_VERROR on any violation), no golden artifact.
//
// Bit-63 reading (decided here, the mcnux_emission.hxx precedent): the RAW
// AMReX idcpu word has bit 63 SET on every live particle by construction —
// it is AMReX's validity flag (pack_id, amrex/Src/Particle/AMReX_Particle.H)
// — so the Verification bullet "bit 63 clear" of
// specs/particle-container-and-gpu.md is testable only on the REPACKED
// logical key q = (cpu << 39) | id, exactly the packet_rng_key packing that
// the RNG already uses for the same reason. The check therefore samples ids
// (never storage-slot indices), repacks, and asserts on the logical key.
//
// Rank-local by construction (the harness runs NPROCS 1); the function-static
// sets persist across the run, which is what makes "no retired id ever
// reappears" checkable over the whole run.
extern "C" void MCNuX_IdContractCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_IdContractCheck;
  DECLARE_CCTK_PARAMETERS;


  // Gather every live packet's raw idcpu word to the host (tile SoA vectors
  // live in device memory on a GPU build).
  std::vector<std::uint64_t> raw;
  for_each_packet_tile_raw([&](const CarpetX::level_t, PacketContainer &, const PacketIter &pti) {
    const auto &idcpu =
        pti.GetParticleTile().GetStructOfArrays().GetIdCPUData();
    const std::size_t n0 = raw.size();
    raw.resize(n0 + idcpu.size());
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, idcpu.begin(), idcpu.end(),
                     raw.begin() + n0);
  });
  amrex::Gpu::streamSynchronize();

  static std::set<std::uint64_t> ever_live; // every logical key ever seen
  static std::set<std::uint64_t> retired;   // keys that have vanished
  static std::set<std::uint64_t> prev_live; // live keys at the last check

  std::set<std::uint64_t> live;
  for (const std::uint64_t word : raw) {
    // Raw-word validity: after the driver's Redistribute() (default
    // remove_negative = true) no invalidated slot may survive in the tiles.
    if (!(word >> 63))
      CCTK_VERROR("[MCNX-GPU-04] id contract: an INVALID packet slot "
                  "(idcpu = 0x%llx) survived Redistribute()",
                  static_cast<unsigned long long>(word));
    const long long id = amrex::particle_impl::unpack_id(word);
    const int cpu = amrex::particle_impl::unpack_cpu(word);
    if (id < 1 || id > (1ll << 39) - 3)
      CCTK_VERROR("[MCNX-GPU-04] id contract: packet id %lld outside "
                  "[1, 2^39 - 3]",
                  id);
    if (cpu < 0 || cpu >= (1 << 24))
      CCTK_VERROR("[MCNX-GPU-04] id contract: packet cpu %d outside "
                  "[0, 2^24)",
                  cpu);
    const std::uint64_t q = packet_rng_key(static_cast<std::uint64_t>(id),
                                           static_cast<std::uint64_t>(cpu));
    if (q >> 63)
      CCTK_VERROR("[MCNX-GPU-04] id contract: logical key 0x%llx has "
                  "bit 63 set",
                  static_cast<unsigned long long>(q));
    if (!live.insert(q).second)
      CCTK_VERROR("[MCNX-GPU-04] id contract: duplicate live packet id "
                  "%lld (cpu %d)",
                  id, cpu);
    if (retired.count(q))
      CCTK_VERROR("[MCNX-GPU-04] id contract: retired packet id %lld "
                  "(cpu %d) reappeared",
                  id, cpu);
    ever_live.insert(q);
  }

  // Keys live at the last check but absent now have been removed: their id
  // values are retired for the rest of the run.
  for (const std::uint64_t q : prev_live)
    if (!live.count(q))
      retired.insert(q);
  prev_live = std::move(live);

  CCTK_VINFO("MCNuX id-contract check: %zu live, %zu ever live, %zu retired "
             "(all [MCNX-GPU-04] assertions passed)",
             prev_live.size(), ever_live.size(), retired.size());
}

// ---------------------------------------------------------------------------
// Statistical-reduction writer  (MCNuX::mcnux_stats_beam_diag)
// ---------------------------------------------------------------------------
// The `stats-beam` benchmark writer ([MCNX-INT-01]/[MCNX-INT-03],
// specs/neutrino-matter-interactions.md:197-200; [MCNX-VER-07],
// verification-suite-design.md:265): reduce the episode driver's
// pure-absorber beam step into (estimate, expected, sigma, z) rows through
// the frozen MCNuX::zscore() (called verbatim, never reimplemented) and the
// shared StatsDiagView scaffold. Sigma formulas are benchmark-owned
// (mcnux_stats_beam.hxx), never added to mcnux_stats.hxx (its binding
// non-goal). Acceptance |z| <= 4 is judged once at golden capture;
// thereafter the archived z values are golden numbers diffed at 1e-12.
//
// Row layout (SIZE=2):
//   0  transmitted packet count vs N_p exp(-kappa_a L): estimate = the
//      [MCNX-GPU-05] escape-tally count of the beam species (nu_e — with
//      kappa_s = 0 every non-absorbed packet provably reaches the far face:
//      the Dt_s = +inf branch of interaction_time), expected = N_p p with
//      p = p_transmission(kappa_code, L_code), sigma = sqrt(N_p p (1 - p))
//      (binomial; mcnux_stats_beam.hxx). kappa_code comes from kappa_a0[0]
//      (cgs cm^-1) via opacity_cgs_to_code — never a retyped literal — and
//      L_code = x_hi - beam_x0 from the SAME level geometry whose
//      (prob_lo, prob_hi) drive the driver's outside_domain escape check.
//   1  exact count closure: estimate = transmitted + absorbed,
//      expected = N_p, sigma = 1.0 — so z is the raw packet discrepancy
//      (0 at closure; sigma = 1 avoids the sigma = 0 z pathology of an
//      exact check). The [MCNX-INT-03] discreteness observable: every
//      packet is resolved whole, absorbed-or-escaped, within the step.
//
// Both tallies are RUN-CUMULATIVE (escape_run_tally() and
// g_absorbed_run_count above), which equals the per-step value here: the
// benchmark runs exactly ONE transport step. The AT initial leg keeps the
// deterministic zero fill (no transport has run).
extern "C" void MCNuX_StatsBeam(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_StatsBeam;
  DECLARE_CCTK_PARAMETERS;


  constexpr int expected_rows = 2;
  const int nrows = diag_array_size("MCNuX::mcnux_stats_beam_diag");
  if (nrows != expected_rows)
    CCTK_VERROR("MCNuX::mcnux_stats_beam_diag has SIZE=%d but MCNuX_StatsBeam "
                "writes %d check rows; the two must agree "
                "(MCNuX/interface.ccl)",
                nrows, expected_rows);

  const StatsDiagView view{sbeam_estimate, sbeam_expected, sbeam_sigma,
                           sbeam_z, nrows};
  view.zero_fill();

  const auto put = [&](int r, const ZScore &zs) {
    view.put(r, zs);
    CCTK_VINFO("MCNuX stats-beam row %d: estimate = %.17g, expected = %.17g, "
               "sigma = %.17g, z = %.17g  %s",
               r, zs.estimate, zs.expected, zs.sigma, zs.z,
               zs.pass ? "PASS" : "FAIL");
  };

  // In-step only (the AT initial leg keeps the zero fill above).
  if (cctk_iteration > 0) {
    // Slab length along the beam: the far x face minus the seed plane, on
    // the patch-0 level-0 geometry (single-patch unigrid benchmark; the
    // driver's escape predicate uses the same ProbLo/ProbHi).
    const amrex::Geometry &geom = CarpetX::geometry(level_handle(0, 0));
    const double L_code = geom.ProbHi(0) - beam_x0;
    const double kappa_code = opacity_cgs_to_code(kappa_a0[0]);
    if (!(kappa_code > 0.0) || !(L_code > 0.0))
      CCTK_VERROR("MCNuX stats-beam needs kappa_a0[0] > 0 and beam_x0 < x_hi "
                  "(got kappa_code = %.17g, L_code = %.17g): a degenerate "
                  "transmission probability p in {0, 1} has sigma = 0 and no "
                  "statistical content ([MCNX-VER-07])",
                  kappa_code, L_code);

    const double N_p = double(beam_num_packets);
    const double p = p_transmission(kappa_code, L_code);
    const double transmitted =
        escape_run_tally().v[escape_slot(0, escape_channel_count)];
    const double absorbed = g_absorbed_run_count;

    put(0, zscore(transmitted, N_p * p, sigma_beam_transmission(N_p, p)));
    put(1, zscore(transmitted + absorbed, N_p, 1.0));
  }
}

// ---------------------------------------------------------------------------
// Statistical-reduction writer  (MCNuX::mcnux_stats_scatterbox_diag)
// ---------------------------------------------------------------------------
// The `stats-scatterbox` benchmark writer ([MCNX-INT-02]/[MCNX-INT-04],
// specs/neutrino-matter-interactions.md:201-207; [MCNX-VER-07],
// verification-suite-design.md:266): reduce the episode driver's uniform
// pure-scattering box step into (estimate, expected, sigma, z) rows through
// the frozen MCNuX::zscore() (called verbatim, never reimplemented) and the
// shared StatsDiagView scaffold. Poisson sigma formulas are benchmark-owned
// (mcnux_stats_scatterbox.hxx, never mcnux_stats.hxx — its binding
// non-goal); the isotropy sigmas are the REUSED sigma_isotropy_* pair of
// mcnux_stats_emission.hxx (identical draw distribution, see that header).
// Acceptance |z| <= 4 is judged once at golden capture; thereafter the
// archived z values are golden numbers diffed at 1e-12.
//
// The Poisson expectation: l_path := c * Delta t of the SINGLE transport
// step = cctk_delta_time in code units (the pinned operational definition —
// a null packet on the at-rest Minkowski background moves at coordinate
// speed 1 through every scattering direction change), and
// lambda = kappa_s_code * l_path with kappa_s_code =
// opacity_cgs_to_code(kappa_s0[0]) — the episode driver's own conversion
// path for the analytic nu_e coefficients, never a retyped literal. The
// per-cell episode redraw is statistically exact by memorylessness in the
// uniform medium, so per-packet counts are exactly Poisson(lambda)
// (mcnux_stats_scatterbox.hxx).
//
// Row layout (SIZE=5; n_ev = Sum k the realized scattering-event count):
//   0  Poisson sample mean: kbar = Sum k / N_p vs lambda,
//      sigma = sigma_poisson_mean(lambda, N_p);
//   1  Poisson unbiased sample variance:
//      S^2 = (Sum k^2 - N_p kbar^2)/(N_p - 1) vs lambda,
//      sigma = sigma_poisson_variance(lambda, N_p) (documented large-N
//      leading order (lambda + 2 lambda^2)/N_p);
//   2  post-scatter isotropy, cos theta first moment: Sum cos theta / n_ev
//      vs 0, sigma = sigma_isotropy_costheta(n_ev);
//   3  post-scatter isotropy, phi first moment: Sum phi / n_ev vs pi,
//      sigma = sigma_isotropy_phi(n_ev);
//   4  exact closure: packets sampled vs N_p at sigma = 1, so z is the raw
//      packet discrepancy (0 at closure; the sigma = 1 convention of the
//      beam's closure row).
//
// The accumulator is RUN-CUMULATIVE (g_scatterbox_run above), which equals
// the per-step value here: the benchmark runs exactly ONE transport step.
// The AT initial leg keeps the deterministic zero fill. Hard errors on the
// three outcomes the design proves impossible (zero realized events, any
// absorption, any escape): each would silently bias the statistics, so a
// violated design assumption must abort rather than mis-capture.
extern "C" void MCNuX_StatsScatterbox(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_StatsScatterbox;
  DECLARE_CCTK_PARAMETERS;


  constexpr int expected_rows = 5;
  const int nrows = diag_array_size("MCNuX::mcnux_stats_scatterbox_diag");
  if (nrows != expected_rows)
    CCTK_VERROR("MCNuX::mcnux_stats_scatterbox_diag has SIZE=%d but "
                "MCNuX_StatsScatterbox writes %d check rows; the two must "
                "agree (MCNuX/interface.ccl)",
                nrows, expected_rows);

  const StatsDiagView view{sscat_estimate, sscat_expected, sscat_sigma,
                           sscat_z, nrows};
  view.zero_fill();

  const auto put = [&](int r, const ZScore &zs) {
    view.put(r, zs);
    CCTK_VINFO("MCNuX stats-scatterbox row %d: estimate = %.17g, expected = "
               "%.17g, sigma = %.17g, z = %.17g  %s",
               r, zs.estimate, zs.expected, zs.sigma, zs.z,
               zs.pass ? "PASS" : "FAIL");
  };

  // In-step only (the AT initial leg keeps the zero fill above).
  if (cctk_iteration > 0) {
    const double kappa_code = opacity_cgs_to_code(kappa_s0[0]);
    const double l_path = cctk_delta_time; // c dt, code units (c = 1)
    const double lambda = kappa_code * l_path;
    const double N_p = double(scatterbox_num_packets);
    if (!(lambda > 0.0) || !(N_p > 1.0))
      CCTK_VERROR("MCNuX stats-scatterbox needs kappa_s0[0] > 0, dt > 0, and "
                  "at least two packets (got lambda = %.17g, N_p = %.17g): a "
                  "zero-rate box has sigma = 0 and no statistical content, "
                  "and the unbiased variance needs N_p - 1 > 0 "
                  "([MCNX-VER-07])",
                  lambda, N_p);

    const double sum_k = g_scatterbox_run[0];
    const double sum_k2 = g_scatterbox_run[1];
    const double sampled = g_scatterbox_run[2];
    const double sum_costheta = g_scatterbox_run[3];
    const double sum_phi = g_scatterbox_run[4];

    // Design guarantees of the benchmark (kappa_a = 0, seeding cube +
    // path length strictly inside the domain): no absorption, no escape,
    // and a nonzero realized event count. Any violation biases the Poisson
    // and isotropy statistics — hard error, never a silent mis-capture.
    if (!(sum_k > 0.0))
      CCTK_VERROR("MCNuX stats-scatterbox realized ZERO scattering events "
                  "(expected ~ N_p lambda = %.17g): the pure-scattering box "
                  "produced no statistics to reduce",
                  N_p * lambda);
    if (g_absorbed_run_count != 0.0)
      CCTK_VERROR("MCNuX stats-scatterbox counted %.17g absorption events, "
                  "but the pure-scattering design (kappa_a0 = 0 -> "
                  "Delta t_a = +inf) proves zero are reachable",
                  g_absorbed_run_count);
    double escaped = 0.0;
    for (int i = 0; i < escape_num_slots; ++i)
      escaped += escape_run_tally().v[i];
    if (escaped != 0.0)
      CCTK_VERROR("MCNuX stats-scatterbox tallied nonzero escapes (slot sum "
                  "%.17g), but the seeding-cube + path-length construction "
                  "(h + c dt inside the domain half-width) proves zero are "
                  "reachable",
                  escaped);

    const double kbar = sum_k / N_p;
    const double svar = (sum_k2 - N_p * kbar * kbar) / (N_p - 1.0);

    put(0, zscore(kbar, lambda, sigma_poisson_mean(lambda, N_p)));
    put(1, zscore(svar, lambda, sigma_poisson_variance(lambda, N_p)));
    put(2, zscore(sum_costheta / sum_k, 0.0, sigma_isotropy_costheta(sum_k)));
    put(3, zscore(sum_phi / sum_k, detail::pi, sigma_isotropy_phi(sum_k)));
    put(4, zscore(sampled, N_p, 1.0));
  }
}

} // namespace MCNuX
