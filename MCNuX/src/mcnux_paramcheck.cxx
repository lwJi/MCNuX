#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

namespace MCNuX {

// Single-rate pin of specs/carpetx-thorn-integration.md [MCNX-CTX-06].
//
// MCNuX transport is operator-split and advances every packet on every
// refinement level exactly once per coarsest-level Delta t ([MCNX-CTX-05]).
// With CarpetX::use_subcycling = yes the refined levels advance in per-level
// batches with different Delta t, and neither the transport cadence nor the
// packet redistribution point is specified for that regime — it is an open
// question of the spec, and running unspecified is not permitted. The guard
// below keeps that region unreachable: it aborts at CCTK_PARAMCHECK, before
// any evolution can start.
//
// Periodic domains ([MCNX-GPU-05]). The after-step ownership invariant expects
// a packet that crosses a periodic face to be shifted to the opposite side.
// That shift is not implemented: the escape test knows only the domain bounds
// and runs before the redistribution, so it would count such a packet as an
// escape and delete it. Until the shift exists, a run with a periodic
// direction and active transport aborts here. This is an interim default and
// not a rule of the spec.
//
// Refinement levels ([MCNX-PKT-02], [MCNX-HYD-05]). The emission count pass
// and the source-term deposits walk every level without a mask for the cells
// that a finer level covers, so a refined region would emit its packets and
// receive its deposits once per level instead of once; the ledger-closure
// sum and the ghost fold are written for one level as well. Until the
// fine-covered mask exists, a run that allows a second level and emits,
// deposits or audits the ledger aborts here. Free streaming of the synthetic
// packets touches none of this and stays allowed. This is an interim default
// and not a rule of the spec: it keeps the two requirements from being
// violated silently.
//
// use_subcycling, periodic and periodic_x/y/z enter scope unqualified via
// DECLARE_CCTK_PARAMETERS from the SHARES: Driver / USES BOOLEAN block of
// MCNuX/param.ccl. CarpetX::max_num_levels is private to the driver and cannot
// be shared; it is read by name.

extern "C" void MCNuX_ParamCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_ParamCheck;
  DECLARE_CCTK_PARAMETERS;

  if (use_subcycling)
    CCTK_VERROR(
        "MCNuX requires CarpetX::use_subcycling = no, but this run sets it to "
        "yes. MCNuX transport is single-rate: it advances all packets on all "
        "refinement levels exactly once per coarsest-level dt, which is "
        "well-defined only when every level shares that timestep. Transport "
        "under subcycling is unspecified (see the open question of "
        "specs/carpetx-thorn-integration.md [MCNX-CTX-06]). Set "
        "CarpetX::use_subcycling = no, or deactivate the MCNuX thorn.");

  // Periodic-domain guard ([MCNX-GPU-05]). A direction is periodic only when
  // the master switch and its own switch are both set; the per-direction
  // switches default to yes, so they must never be tested alone. The three
  // transport switches cover every routine that creates or moves packets (the
  // beam and scatterbox benchmarks require enable_interactions, below); a
  // periodic run without transport keeps running.
  if (periodic && (periodic_x || periodic_y || periodic_z) &&
      (enable_emission || enable_interactions || test_synthetic_packets))
    CCTK_VERROR(
        "MCNuX transport requires a non-periodic domain, but this run sets "
        "CarpetX::periodic = yes (periodic_x = %s, periodic_y = %s, "
        "periodic_z = %s). A packet crossing a periodic face would be "
        "tallied and removed as an escape instead of being wrapped to the "
        "opposite face: the periodic shift of the after-step ownership "
        "invariant (specs/particle-container-and-gpu.md [MCNX-GPU-05]) is "
        "not implemented. Set CarpetX::periodic = no (or every "
        "CarpetX::periodic_<d> = no), or turn off MCNuX::enable_emission, "
        "MCNuX::enable_interactions and MCNuX::test_synthetic_packets.",
        periodic_x ? "yes" : "no", periodic_y ? "yes" : "no",
        periodic_z ? "yes" : "no");

  // Single-level guard ([MCNX-PKT-02], [MCNX-HYD-05]) for the emitting and
  // depositing paths: the emission loop, the episode driver, the synthetic
  // depositor and the ledger closure. test_synthetic_packets is deliberately
  // not in the predicate (unlike the periodic guard above): pushing the
  // fixture packets along geodesics neither emits nor deposits. The beam,
  // scatterbox, event-log and stats-emission switches require one of the four
  // switches (below), so they are covered.
  //
  // The test is on the level limit, not on the number of levels: no level
  // exists yet at CCTK_PARAMCHECK, the limit cannot be steered while the
  // regrid controls can, and the level count never exceeds the limit. One
  // test here therefore covers the initial regrid, later regrids and
  // recovery. The price is that a run which allows a second level but never
  // refines is refused too.
  if (enable_emission || enable_interactions || test_synthetic_deposit ||
      test_ledger_closure) {
    int type = -1;
    const void *const levels_ptr =
        CCTK_ParameterGet("max_num_levels", "CarpetX", &type);
    if (!levels_ptr || type != PARAMETER_INT)
      CCTK_VERROR(
          "MCNuX cannot read CarpetX::max_num_levels, which it needs to "
          "verify that this run has a single refinement level (lookup %s, "
          "parameter type %d). MCNuX emission, deposition and ledger closure "
          "are not valid on more than one level ([MCNX-PKT-02], "
          "[MCNX-HYD-05]), so the run is refused rather than left unchecked.",
          levels_ptr ? "succeeded" : "failed", type);
    const int max_levels = *static_cast<const CCTK_INT *>(levels_ptr);
    if (max_levels > 1)
      CCTK_VERROR(
          "MCNuX emission, deposition and ledger closure require a single "
          "refinement level, but this run sets CarpetX::max_num_levels = %d "
          "with MCNuX::enable_emission = %s, MCNuX::enable_interactions = "
          "%s, MCNuX::test_synthetic_deposit = %s, "
          "MCNuX::test_ledger_closure = %s. The emission count pass and the "
          "source-term deposits walk every level without masking the cells "
          "covered by a finer level, so a refined region would emit and "
          "deposit once per level (specs/packet-representation-and-sampling.md "
          "[MCNX-PKT-02]), and the ledger-closure sum and the ghost fold are "
          "single-level (specs/hydro-coupling-source-terms.md [MCNX-HYD-05]). "
          "The level limit is tested, not the number of levels in use, so a "
          "run that never refines is refused as well. Set "
          "CarpetX::max_num_levels = 1, or turn off all four switches "
          "(free streaming of MCNuX::test_synthetic_packets is allowed on "
          "refined grids).",
          max_levels, enable_emission ? "yes" : "no",
          enable_interactions ? "yes" : "no",
          test_synthetic_deposit ? "yes" : "no",
          test_ledger_closure ? "yes" : "no");
  }

  // The alpha check ([MCNX-TRP-04]) tests the selection rule, which only the
  // relabeled scheme without a fixed alpha uses; a fixed alpha may exceed the
  // bound legitimately.
  if (test_trp_alpha_diag && (!CCTK_EQUALS(trapped_scheme, "relabeled") ||
                              trp_alpha_fixed > 0.0))
    CCTK_VERROR(
        "MCNuX::test_trp_alpha_diag = yes requires MCNuX::trapped_scheme = "
        "\"relabeled\" and no fixed alpha (MCNuX::trp_alpha_fixed = -1): it "
        "checks the alpha-selection rule, which is not in use otherwise "
        "([MCNX-TRP-04]). Select the rule, or turn the check off.");

  // Ledger-closure auditability guard ([MCNX-HYD-05]): the synthetic-deposit
  // fixture normalizes with synthfix::dV * synthfix::dt = 0.5 while the real
  // emission contributor normalizes with the grid's cell volume times the
  // run's dt. Both land in the same grid sum, so with both active no single
  // scalar multiplier can reconstruct Sum_cells (source)*dV*dt and the
  // closure is un-auditable. Forbid the mix rather than silently mis-close.
  if (test_ledger_closure && test_synthetic_deposit && enable_emission)
    CCTK_VERROR(
        "MCNuX::test_ledger_closure = yes cannot audit a run with BOTH "
        "MCNuX::test_synthetic_deposit = yes AND MCNuX::enable_emission = "
        "yes: the two contributors deposit with different dV*dt "
        "normalization pairs (the fixture's synthetic constants vs the "
        "grid's cell volume times the run's dt) into the same source-term "
        "sum, so no single grid-side multiplier closes the ledger "
        "([MCNX-HYD-05], specs/hydro-coupling-source-terms.md:177-188). "
        "Disable one of the two contributors, or turn the closure audit "
        "off.");
  // The same auditability guard for the episode driver: its scattering and
  // absorption deposits also normalize with the grid's cell volume times the
  // run's dt, so mixing it with the synthetic fixture's 0.5 pair under the
  // closure is equally un-auditable.
  if (test_ledger_closure && test_synthetic_deposit && enable_interactions)
    CCTK_VERROR(
        "MCNuX::test_ledger_closure = yes cannot audit a run with BOTH "
        "MCNuX::test_synthetic_deposit = yes AND MCNuX::enable_interactions = "
        "yes: the two contributors deposit with different dV*dt "
        "normalization pairs (the fixture's synthetic constants vs the "
        "grid's cell volume times the run's dt) into the same source-term "
        "sum, so no single grid-side multiplier closes the ledger "
        "([MCNX-HYD-05], specs/hydro-coupling-source-terms.md:177-188). "
        "Disable one of the two contributors, or turn the closure audit "
        "off.");

  // Statistical-reduction writer guard ([MCNX-VER-07]): the stats-emission
  // rows reduce the emission step, so without the emission loop there is
  // nothing to reduce and every packet row would abort on its zero-count
  // guard at the first transport step.
  if (test_stats_emission && !enable_emission)
    CCTK_VERROR(
        "MCNuX::test_stats_emission = yes requires MCNuX::enable_emission = "
        "yes: the statistical-reduction writer MCNuX_StatsEmission reduces "
        "the production emission step ([MCNX-PKT-06]/[MCNX-VER-07], the "
        "`stats-emission` benchmark of "
        "specs/verification-suite-design.md:255-279); without the emission "
        "loop there is no step to reduce. Enable emission, or turn the "
        "statistical writer off.");
  if (test_stats_emission && CCTK_EQUALS(opacity_source, "table"))
    CCTK_VERROR(
        "MCNuX::test_stats_emission = yes requires MCNuX::opacity_source = "
        "\"analytic\": the weaklib tables emit no nu_x ([MCNX-OPA-05]), and "
        "MCNuX_StatsEmission needs packets of every species ([MCNX-VER-07]). "
        "Use the analytic coefficient source, or turn the statistical writer "
        "off.");

  // stats-beam guards ([MCNX-VER-07]; the test_stats_emission precedent
  // above and the id-collision precedent below): the beam benchmark reduces
  // the episode driver's absorption/escape resolution, so the driver must
  // run; and its seeder writes hard-coded packet ids 1..beam_num_packets
  // with cpu 0 without touching the AMReX id counter, so any other packet
  // producer/seeder in the same run is an id-collision or duplicate-seeder
  // hazard.
  if (test_stats_beam && !enable_interactions)
    CCTK_VERROR(
        "MCNuX::test_stats_beam = yes requires MCNuX::enable_interactions = "
        "yes: the beam-attenuation writer MCNuX_StatsBeam reduces the episode "
        "driver's pure-absorber resolution of the beam "
        "([MCNX-INT-01]/[MCNX-INT-03], the `stats-beam` benchmark of "
        "specs/verification-suite-design.md:265); without the driver no "
        "packet is ever absorbed or escapes. Enable interactions, or turn "
        "the beam benchmark off.");
  if (test_stats_beam && CCTK_EQUALS(opacity_source, "table"))
    CCTK_VERROR(
        "MCNuX::test_stats_beam = yes requires MCNuX::opacity_source = "
        "\"analytic\": the expected transmission is computed from the "
        "analytic opacity MCNuX::kappa_a0[0], not from the weaklib tables "
        "([MCNX-VER-07]). Use the analytic coefficient source, or turn the "
        "beam benchmark off.");
  if (test_stats_beam && enable_emission)
    CCTK_VERROR(
        "MCNuX::test_stats_beam = yes is incompatible with "
        "MCNuX::enable_emission = yes: the beam seeder writes hard-coded "
        "packet ids 1..beam_num_packets without touching the AMReX id "
        "counter, so production packets created by the emission loop would "
        "collide with them ([MCNX-GPU-04] id uniqueness), and emitted "
        "packets would contaminate the beam's transmitted/absorbed count "
        "closure.");
  if (test_stats_beam && test_synthetic_packets)
    CCTK_VERROR(
        "MCNuX::test_stats_beam = yes is incompatible with "
        "MCNuX::test_synthetic_packets = yes: both are initial-time packet "
        "seeders writing hard-coded id ranges starting at 1, so their ids "
        "would collide ([MCNX-GPU-04] id uniqueness), and the fixture "
        "packets would contaminate the beam's transmitted/absorbed count "
        "closure.");

  // stats-scatterbox guards (the stats-beam block above, cloned: same
  // driver-must-run reasoning and the same hard-coded-ids-1..N seeder
  // hazard; additionally the beam seeder itself collides — both seeders
  // write ids 1..N with cpu 0 and would double-seed the population).
  // Event-log guard ([MCNX-VER-06]): the log's rows are the episodes of
  // EpisodeAdvance, which only runs with the episode driver on.
  if (test_event_log && !enable_interactions)
    CCTK_VERROR(
        "MCNuX::test_event_log = yes requires MCNuX::enable_interactions = "
        "yes: the per-packet event log records the sampling episodes of the "
        "episode driver and of the creation-step remainder pass "
        "([MCNX-INT-06], the `interactions-fixedseed` benchmark of "
        "specs/verification-suite-design.md [MCNX-VER-06]); without "
        "interactions there are no episodes to log. Enable interactions, or "
        "turn the event log off.");

  if (test_stats_scatterbox && !enable_interactions)
    CCTK_VERROR(
        "MCNuX::test_stats_scatterbox = yes requires "
        "MCNuX::enable_interactions = yes: the collision-statistics writer "
        "MCNuX_StatsScatterbox reduces the episode driver's scattering "
        "resolution of the box ([MCNX-INT-02]/[MCNX-INT-04], the "
        "`stats-scatterbox` benchmark of "
        "specs/verification-suite-design.md:266); without the driver no "
        "packet ever scatters. Enable interactions, or turn the scatterbox "
        "benchmark off.");
  if (test_stats_scatterbox && CCTK_EQUALS(opacity_source, "table"))
    CCTK_VERROR(
        "MCNuX::test_stats_scatterbox = yes requires MCNuX::opacity_source = "
        "\"analytic\": the expected event counts are computed from the "
        "analytic opacity MCNuX::kappa_s0[0], not from the weaklib tables "
        "([MCNX-VER-07]). Use the analytic coefficient source, or turn the "
        "scatterbox benchmark off.");
  if (test_stats_scatterbox && enable_emission)
    CCTK_VERROR(
        "MCNuX::test_stats_scatterbox = yes is incompatible with "
        "MCNuX::enable_emission = yes: the scatterbox seeder writes "
        "hard-coded packet ids 1..scatterbox_num_packets without touching "
        "the AMReX id counter, so production packets created by the emission "
        "loop would collide with them ([MCNX-GPU-04] id uniqueness), and "
        "emitted packets would contaminate the per-packet Poisson count "
        "statistics.");
  if (test_stats_scatterbox && test_synthetic_packets)
    CCTK_VERROR(
        "MCNuX::test_stats_scatterbox = yes is incompatible with "
        "MCNuX::test_synthetic_packets = yes: both are initial-time packet "
        "seeders writing hard-coded id ranges starting at 1, so their ids "
        "would collide ([MCNX-GPU-04] id uniqueness), and the fixture "
        "packets would contaminate the per-packet Poisson count statistics.");
  if (test_stats_scatterbox && test_stats_beam)
    CCTK_VERROR(
        "MCNuX::test_stats_scatterbox = yes is incompatible with "
        "MCNuX::test_stats_beam = yes: both are initial-time packet seeders "
        "writing hard-coded id ranges starting at 1, so their ids would "
        "collide ([MCNX-GPU-04] id uniqueness), and each fixture would "
        "contaminate the other benchmark's statistics.");

  if (enable_emission && test_synthetic_packets)
    CCTK_VERROR(
        "MCNuX::enable_emission = yes is incompatible with "
        "MCNuX::test_synthetic_packets = yes: the synthetic fixture seeds "
        "hard-coded packet ids 1..8 without touching the AMReX id counter, so "
        "production packets created by the emission loop would collide with "
        "them ([MCNX-GPU-04] id uniqueness, "
        "specs/particle-container-and-gpu.md).");
}

} // namespace MCNuX
