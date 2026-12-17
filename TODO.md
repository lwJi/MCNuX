# TODO — MCNuX build plan

Current state, not greenfield: units/conventions, RNG core, geodesic propagation, SoA packet container, analytic-mode emission, the scatter/absorb episode driver, escape tallies, the source-term ledger, the trapped-regime opacity relabeling with its α-selection, and CI are built and covered by 21 harness tests and 188 selftest rows. Remaining work: (1) two conformance fixes plus the table-residency chain that makes `opacity_source="table"` runnable, (2) the diffusion approximation and the equilibrium/diffusion statistical benchmarks, (3) driver-integration benchmarks and gates, (4) remaining verification, optional Tmunu, and hygiene.

## Standing facts every item inherits

- The selftest row table in `mcnux_selftest.cxx` is APPEND-ONLY; the next free row index is **188** (rows 0..187 occupied, `SIZE=188` at `MCNuX/interface.ccl:61`). New checks go in a per-domain `mcnux_selftest_<domain>.cxx` with the appender declared in `mcnux_selftest.hxx`; new rows mean growing SIZE and re-capturing the `unit-selftest` golden. Each task claims the then-current next index at build time; never renumber. Every new shared header is included from `stub.cxx`.
- Golden TSVs are captured from sandbox harness runs, never hand-authored; the first run against an empty golden dir is the capture step. The harness diffs at ABSTOL=RELTOL=1e-12 (`MCNuX/test/test.ccl`, no per-test blocks), `NPROCS 1`, seed `1296518744`.
- Stats-tier sigma formulas live in benchmark-owned headers (precedent `mcnux_stats_emission.hxx`), never in `mcnux_stats.hxx`. Writers use the shared `StatsDiagView` scaffold (`mcnux_stats_writer.hxx`) and `MCNuX::zscore` (`mcnux_stats.hxx`): estimate/expected/sigma/z rows, |z| ≤ 4 at capture, `stats_default_num_packets=1048576`. Exemplars: `MCNuX_StatsEmission`, `MCNuX_StatsBeam`, `MCNuX_StatsScatterbox`. No seed shopping ([MCNX-RNG-07]).
- Table consumers use `RangedTableCoefficients`, never the bare `BaselineTableCoefficients` assembly.
- Deliberately-aborting runs, and anything else the harness scores as failure, are script gates on the `agent_scripts/gate_paramcheck.sh` + `agent_scripts/gates/*.par` pattern.
- The production tables are present in the sandbox at `$HOME/Datas/wl_tables/use_for_production/wl-*.h5` (verified this plan run: EOS, EmAb, Iso, plus the non-baseline NES/Pair/Brem). CI has no tables, so table gates are sandbox-only until the owner decides otherwise (see Decisions).
- Line anchors inside carried-forward `notes:` predate the `<carpetx.hxx>` migration (commit 5617874) and may have drifted; locate code by symbol. Lines starting `Update 2026-12-17:` are current.

## Tier 1 — Conformance fixes and table mode

- [x] Re-capture the `minkowski-freestream` golden on the current sandbox toolchain (bitwise hygiene)
  - spec: specs/verification-suite-design.md:234-253 ([MCNX-VER-06], golden data at ABSTOL=RELTOL=1e-12)
  - tests: before re-capture, confirm the only difference is the ~1-ulp line; after it, a repeat harness run reports "files identical" instead of "passed only to set tolerance"; straight lines and constant `p_i` still hold
  - notes: pre-existing, PROVEN not caused by the trp-wiring change (stash-baseline rebuild+run at HEAD reproduces it): `mcnux-mcnux_packet_diag.it000004.x.tsv` has a 1-line ~1-ulp diff vs the committed golden on this sandbox — passes within tolerance but is the only non-bitwise test. Low cost, single golden file. DONE: one line changed (packet i=7, positions only, abs diff <= 1.1e-16); two pre-capture runs were byte-identical; the full suite is now 19/19 with 0 tests passing only to tolerance; straight lines and constant `p_i` re-checked on the new golden. The cause of the old difference was not investigated. Bitwise identity holds for this arm64 sandbox toolchain only; tolerances are unchanged.

- [x] Honor the packet creation time: transport each new packet from `t_create` to the end of its creation step [MCNX-PKT-03, MCNX-INT-02, MCNX-TRP-06]
  - spec: specs/packet-representation-and-sampling.md:107-117; specs/neutrino-matter-interactions.md:107-112 (first episode begins at creation time)
  - tests: deterministic check that a free-streaming created packet ends its creation step displaced by exactly its push over `t_n + dt − t_create`; with interactions on, its first episode starts at `t_create` and spans only the remainder; creation draw map (`e = 0`, k = 0..5) unchanged with no extra draws; ledger closure holds to 1e-13; escapes during the partial step are tallied; the `trp-alpha-limit` pair still shares identical goldens; only goldens of emission-enabled runs move, each re-captured and explained
  - notes: carried from the prior Decisions entry, verbatim: "Creation-time propagation semantics [MCNX-PKT vs runtime]: `packet-representation-and-sampling.md:116-117` says newly created packets propagate from their creation time to end-of-step; the runtime consumes the creation-time uniform per the draw map but discards it — packets get their first full-dt push next step (documented deferral, `mcnux_emission.cxx:22-25,380-382`). Decide: amend the spec prose to permit full-dt-next-step semantics, or open a coordinated PKT/GEO implementation task. Do NOT silently implement partial-step propagation without a spec decision." Update 2026-12-17: opened as a task because three specs agree (PKT-03, INT-02 point 1, TRP-06 "created mid-step participate … from their creation time") and the specs are the acceptance source of truth; if the owner amends the specs instead, delete this item. Code: `u_time` is drawn and discarded in `mcnux_emission.cxx` (comments near :23 and :407); `creation_time()` already exists at `mcnux_emission.hxx:354`. Seam: the geodesic push and episode driver run BEFORE emission in a step, so new packets need their own remainder pass followed by `Redistribute()`. `MCNuX_Emission`'s no-escape proof and its header comments stop holding. Emission-enabled goldens: `emission-fixedseed`, `emit-smoke`, `interactions-fixedseed`, `stats-emission`, `trp-alpha-limit-{explicit,relabeled}`. Do this before capturing any new emission-enabled golden. DONE: `MCNuX_Emission` runs a remainder pass over only the newly filled slots, before its `Redistribute()`, through the per-packet code now shared in `mcnux_advance.hxx` (`FreeStreamAdvance`, `EpisodeAdvance`); time budget = `creation_remainder(u_time, dt)`, deposits keep the full dt. New tests `creation-remainder-{freestream,episodes}`; suite 21/21 bitwise identical, paramcheck gate passes; CPU build only, no GPU compile was run. Re-captured: `emission-fixedseed`, `emit-smoke`, `interactions-fixedseed`, `trp-alpha-limit-{explicit,relabeled}` (pair still byte-identical); `stats-emission` did not move. LIMIT: closure at 1e-13 holds on all goldens, but not when a packet interacts after crossing the outer domain face; see the first item under Discovered. Emission-only runs still do not move packets after their creation step, because the push is scheduled only for synthetic packets.

- [x] Extend the paramcheck gate to the table-mode and fixture-collision guards [MCNX-GPU-10]
  - spec: specs/particle-container-and-gpu.md:299-311
  - tests: gate cases for table+emission, table+interactions, relabeled+table, and one seeder collision each abort at paramcheck with MCNuX's documented message; a matching valid parfile of each runs; the existing subcycling cases still pass
  - notes: `agent_scripts/gates/` covers only subcycling today, while `mcnux_paramcheck.cxx` carries many more guards. Do before the table consumers below, which flip the table cases from "aborts" to "runs". DONE: `gate_paramcheck.sh` is now a list of `gate_case` entries (flipped key, abort parfile + expected message, valid twin + run evidence); new pairs `gates/{table_emission,table_interactions,table_relabeled,seeder_collision}_{abort,ok}.par`. All 5 aborts and 5 valid runs pass; wrong-message, drifted-twin and unflipped-key controls each made the gate fail. No thorn source changed, so the regression harness was not re-run. When a table consumer is wired, relax its guard and turn its `table_*` entry into a table-mode smoke run. The "no evolution" check must match `MCNuX transport step [0-9]`, because the schedule listing printed before paramcheck contains the bare text. LIMITS: `table_relabeled_ok` runs with both drivers off, so it evaluates no coefficients; only the emission/synthetic-seeder collision is gated, not the beam and scatterbox guards.

- [x] Table-path parameters and once-per-run load lifecycle [MCNX-GPU-08, MCNX-OPA-08]
  - spec: specs/particle-container-and-gpu.md:266-282; production filenames at specs/opacity-eos-evaluation.md:78-89
  - tests: script gate: a nonexistent path and a structurally malformed file each abort before evolution with the documented reason and no fallback; valid paths load with a load-count observable of exactly one per table; loaded species count equals `num_tabulated_species`
  - notes: load-bearing for the whole table chain. No table-residency layer exists anywhere in `MCNuX/src` (grep for `ResidentTable|read_eos_table|read_emab_table|read_scat_iso_table|wli::io` — zero hits); both runtime consumers construct `RangedTableCoefficients` with null views (`mcnux_interactions.cxx:100-112`, `mcnux_emission.cxx:125-132`), safe only because `mcnux_paramcheck.cxx:37-53` hard-forbids `opacity_source="table"` with `enable_emission`/`enable_interactions`. Scope: `param.ccl` table-path parameters (none exist today, `param.ccl:101-137`); once-per-run load via WeakLibInterp readers (`WeakLibInterp/src/io/wli_io_eos.H:34-112`, `wli_io_opacity.H`); device upload via `wli::ResidentTable<D>` (`WeakLibInterp/src/core/wli_table.H:60-134`); populate a live `BaselineTableViews` (`mcnux_table_coeffs.hxx:105`); hard-fail before evolution on missing/malformed tables. FIRST confirm the sandbox weaklib `.h5` path (`agent_scripts/sandbox/setup.sh` performs a "weaklib-table symlink"; only `.h5ls` structural snapshots were located under `WeakLibInterp/specs/fixtures/`) before writing the parfile/gate. Update 2026-12-17: split in two, this item covers parameters + load, the next covers device upload + views. The `.h5` path question is RESOLVED (see Standing facts). Grep re-confirmed: still no reader call or table-path parameter in `MCNuX/`. Because the paramcheck guards still block both consumers, the gate needs a test-only load switch. Confirm which schedule bin is safe for the collective readers (after MPI/AMReX initialization, before the first transport step). DONE: parameters `eos_table_path`, `emab_table_path`, `iso_table_path` (default empty) and the load-only switch `test_table_load`; `MCNuX_LoadTables` runs `AT CCTK_PARAMCHECK AFTER MCNuX_ParamCheck` (the one bin CarpetX traverses once, on fresh start and recovery), validates structure with `table_defect` (`mcnux_table_load.hxx`) and aborts with no fallback. Selftest rows 174..183; suite 21/21; gate cases `table_load_{ok,missing_abort,emab_abort,iso_abort}` pass. The table guards are unchanged, so only `test_table_load` reaches the load today. LIMITS: recovery was not run (rests on reading CarpetX source); the gate is single-rank (a 2-rank run was checked by hand only); both malformed-file cases are rejected inside the WeakLibInterp reader, so MCNuX's own validators are exercised only by selftest rows on synthetic structs; without tables (CI) only the missing-file abort runs.

- [x] Device residency and populated `BaselineTableViews` [MCNX-GPU-09, MCNX-OPA-01]
  - spec: specs/particle-container-and-gpu.md:284-297; specs/opacity-eos-evaluation.md:174-181
  - tests: residency parity: at pinned in-range (species, E, state) points, coefficients evaluated inside a packet kernel equal the host pure-function evaluation bitwise; on the real tables MCNuX values equal directly-invoked WeakLibInterp `_Point` kernels bitwise; view bundle statically trivially copyable; upload happens once
  - notes: blocked on the load item; its carried-forward notes hold the API anchors (`wli::ResidentTable<D>`, `BaselineTableViews`). Resident values, axes and offsets must be exactly the reader-delivered content, no re-derivation. Confirm that the `rho_min` derived in `mcnux_table_range.hxx` matches the real tables. Real-table checks belong in a gate, since the harness also runs in CI without tables. From the load item: the host content is in `host_baseline_tables()` (`mcnux_table_load.hxx`), a `std::optional` to `reset()` after upload (about 0.9 GB per rank). Find the chemical potentials through `dvByName` with the `eos_mu_*_name` constants; the file's `dvIndices` are 1-based (4 5 6 against 0-based slots 3 4 5) and the reader does not convert them. Reuse `gates/table_load_ok.par` and `check_once` for the upload-once check. DONE: `mcnux_table_residency.{hxx,cxx}` uploads once at the end of `MCNuX_LoadTables`, then resets the host bundle; the owner is released through `amrex::ExecOnFinalize`. Consumers take `resident_table_coefficients()`, which aborts if nothing is resident. Values, offsets, EOS axes and Ye axes are byte copies; the EmAb/Iso E, rho and T axes get one `std::log10` per node, because the readers deliver physical nodes and the kernels need log10 ([MCNX-OPA-03]). Only the three chemical-potential EOS datasets are uploaded. Selftest rows 184..187 check parity on synthetic tables; `MCNuX_TableResidencyCheck` in gate `table_load_ok` checks the real tables over real packets (8 packets x 18 points, 0 mismatches, against both the host pure function and the direct `_Point` kernels). Suite 21/21, gate passes. The three files' lowest density nodes are bitwise identical (1660.5390009964894 g/cm^3) and equal `rho_min_cgs`. LIMITS: CPU build only, so bitwise parity on a GPU is open (device `log10`/`pow`/`exp` may differ from host libm); single rank; the finalize release has no check of its own; CI covers only the synthetic rows, through a plain `ParallelFor`.

- [ ] Device-safe clamp counters with a runtime diagnostic surface [MCNX-GPU-11, MCNX-OPA-06]
  - spec: specs/particle-container-and-gpu.md:313-324; specs/opacity-eos-evaluation.md:241-256
  - tests: evaluated from a device kernel and read back through the runtime channel: an all-in-range fixture reports exactly zero on every axis; a pinned out-of-range fixture reports the exact expected per-axis counts; states below the density floor are not counted; selftest rows for the aggregation arithmetic
  - notes: blocked on the two table tasks above. `mcnux_table_range.hxx:174-210` implements per-axis clamp counters (`c.E/c.rho/c.T/c.Ye`) but nothing aggregates them across launches or surfaces them as an observable. Build a gated `mcnux_clamp_diag` grid-array writer on the `mcnux_escape_diag` precedent (`mcnux_escape.cxx:32-69`, SIZE-agreement abort idiom). Update 2026-12-17: NOT blocked after all: the counters and channel can be built and tested on the synthetic in-memory fixture tables. It must land BEFORE the consumer items, because [MCNX-GPU-10] criterion (d) requires it. `ClampCounters` increments are plain host increments (`mcnux_table_range.hxx`, header comment defers atomics to the first device consumer). The end-to-end off-table leg joins the table-mode smoke runs below.

- [ ] Wire the table source into the interaction driver and relax its guard [MCNX-GPU-10, MCNX-INT-05]
  - spec: specs/particle-container-and-gpu.md:299-311 (relax only when criteria (a)-(d) all hold); specs/neutrino-matter-interactions.md:156-164
  - tests: the gate case flips: a table-mode interactions smoke run starts, steps and produces finite coefficients; νx packets are never absorbed; clamp counts are reported; no null-view evaluator is reachable in table mode; fixed-seed output is identical across two runs
  - notes: blocked on the residency-layer task. Replace the null-view `RangedTableCoefficients` instances at `mcnux_interactions.cxx:112` and `mcnux_emission.cxx:132` with the loaded views; convert emission's log10 `emab_LogEs` bin grid to the linear MeV grid (deferral documented at `mcnux_emission.cxx:70-77`); flip `mcnux_paramcheck.cxx:37-53` from unconditional abort to the criteria-gated relaxation. Per [MCNX-GPU-10]'s all-of-(a)-(d) rule the guard flip cannot precede the loader. Update 2026-12-17: split per consumer (GPU-10 admits one at a time); this item is the interactions half, the next is emission. Blocked on the load, residency and clamp-counter items. Null evaluator now at `mcnux_interactions.cxx:135`; guard at `mcnux_paramcheck.cxx:47`. From the residency item: replace the null `table_eval{}` in `mcnux_interactions.cxx` with `resident_table_coefficients()`. The paramcheck texts in `mcnux_paramcheck.cxx`, two `param.ccl` descriptions and the `trp-alpha-limit-*.par` comments still say no table-residency layer exists; update them together with the gate, which matches the abort text verbatim.

- [ ] Wire the table source into emission and relax its guard [MCNX-GPU-10, MCNX-OPA-04/-05]
  - spec: specs/particle-container-and-gpu.md:299-311; specs/opacity-eos-evaluation.md:193-240; specs/packet-representation-and-sampling.md:107-113 (bin-center energies)
  - tests: the gate case flips to a running table-mode emission smoke run; packet energies equal the table-grid bin centers bitwise and weights equal `E_p/ν`; νx emits exactly zero packets; cells below the density floor emit nothing; clamp counts are reported
  - notes: same blockers as the interactions item, whose carried-forward notes also cover this half. Null evaluator at `mcnux_emission.cxx:139`; fixture grid `nodes_MeV = {5, 15, 25}` at `mcnux_emission.cxx:152` must give way to the table grid (log10 `emab_LogEs` → linear MeV); guard at `mcnux_paramcheck.cxx:37`. The default `E_p` is tied to the analytic fixture and needs a table-mode choice. From the residency item: replace the null `table_eval{}` in `mcnux_emission.cxx` with `resident_table_coefficients()`. The linear-MeV energy nodes are dropped when the host bundle is reset; if bin centers must match the file bitwise, keep or upload them.

- [ ] Relabeled scheme with the table source [MCNX-TRP-02, MCNX-TRP-04]
  - spec: specs/trapped-regime-treatment.md:103-121,145-171; specs/particle-container-and-gpu.md:299-311
  - tests: the relabeled+table gate case flips to a finite smoke run; `κ_a′Δt_c ≤ ξ` holds in every cell; fixed α = 1 reproduces the explicit table-mode run exactly
  - notes: blocked on both table-consumer items. Guard at `mcnux_paramcheck.cxx:59`.

## Tier 2 — Diffusion approximation and statistical benchmarks

- [ ] Per-packet event log and draw-map audit for `interactions-fixedseed` [MCNX-VER-06, MCNX-INT-04/-06, MCNX-RNG-06]
  - spec: specs/verification-suite-design.md:244 ("per-packet event log written as TSV"); specs/neutrino-matter-interactions.md:165 onward
  - tests: the logged `(q, e, k)` sequence matches the INT-06 map exactly, with no extra, missing or reordered draws; each scattering preserves ν and the null condition to 1e-14; two runs give bitwise-identical logs; other goldens unchanged
  - notes: that test's goldens hold only packet and ledger diagnostics today. Capture after the creation-time item. The diffusion driver item reuses this log for its five-draw audit.

- [ ] Diffusion-approximation pure functions [MCNX-TRP-06, MCNX-TRP-08, MCNX-TRP-09]
  - spec: specs/trapped-regime-treatment.md:182-278 (regime entry after each performed scattering; two-branch P-driven displacement draw with closed-form `F(r̃)` inversion to ≤1e-12; two-leg advection/geodesic position update); resolutions at :463-557 are normative
  - tests: compile-time static_asserts (branch-selection fixtures, position-update leg identities in the flat limit) + new selftest rows in `mcnux_selftest_diffusion.cxx`: F-inversion error ≤ 1e-12 in r̃; `r_d ≤ Δt′_rem` always; the atom gives `f_free = 1` exactly
  - notes: new header (e.g. `mcnux_diffusion.hxx`, included from `stub.cxx`) — pure functions only, no driver wiring yet; independently buildable+testable at the pure-function tier. `mcnux_geodesic.hxx:376-386` (`dt_to_face_exit`) deliberately duplicates `mcnux_interactions.hxx`'s `dt_to_cell_exit` (documented deferral, not a defect); this task's position-update work touches both seams — if a shared kinematics header emerges naturally, fold the consolidation in; otherwise leave. Update 2026-12-17: the duplicated pair is now `dt_to_face_exit` (`mcnux_geodesic.hxx:386`) and `dt_to_cell_exit_faces` (`mcnux_interactions.hxx:218`). Any consolidation must leave every golden unchanged.

- [ ] Diffusion momentum model + RNG draw map [MCNX-TRP-10, MCNX-TRP-07]
  - spec: specs/trapped-regime-treatment.md:279-322 (21-value `B_i(f_free)` table, linear interpolation, θ₂ draw with the atom-branch pin `cosθ₂=1`); :323-339 (fixed unconditional 5-draw sequence `k=0..4`)
  - tests: static_asserts + selftest rows: B-table node/interpolation fixtures exact, atom-branch exactness at `f_free=1` (including a zero draw), bit-exact draw-map fixtures (precedent: `mcnux_selftest_emission.cxx`)
  - notes: pairs with the pure-function task above; both precede driver wiring.

- [ ] Wire the diffusion episode into the runtime driver [MCNX-TRP-06, MCNX-TRP-07, MCNX-TRP-09]
  - spec: specs/trapped-regime-treatment.md:182-278 as wired through the [MCNX-INT-04] episode seam; :323-339 for the draw map
  - tests: existing deterministic goldens (`interactions-fixedseed`, `absorb-smoke`) stay bitwise-identical where the criterion never triggers; a fixed-seed golden exercises the diffusion branch: exactly five draws in both branches, at most one episode per (packet, step) and none without a prior scattering, the two legs sum to `Δt_rem` exactly, `f_free = 1` is a pure geodesic push and `f_free → 0` pure advection, ν and null identities to 1e-14, ledger closure to 1e-13
  - notes: blocked on the two diffusion tasks above. Insert the post-scattering regime check and diffusion remainder-of-step outcome into `MCNuX_EpisodeDriver` (`mcnux_interactions.cxx:96-429`) as the alternate outcome after a performed scattering. Needs a `τ_diff` runtime parameter (none exists). Update 2026-12-17: blocked on the event log as well. The spec applies the criterion under the explicit scheme too, with `τ_diff` default 3, so do NOT hide it behind a default-off switch. `stats-scatterbox` sits at λ≈1.994 < 3 and should not trigger; check the other interaction parfiles before assuming their goldens hold. Coefficients, `u^μ` and tetrad stay pinned to the scattering cell; no absorption channel.

- [ ] `stats-equilibration-explicit` / `stats-equilibration-relabeled` pair [MCNX-TRP-01/-04, MCNX-OPA-04, MCNX-CNV-05, MCNX-VER-04/-05]
  - spec: specs/verification-suite-design.md:255-279 (benchmark set), :202-232 (`J_eq` target); specs/trapped-regime-treatment.md:145-171
  - tests: two parfiles + golden stats TSVs, |z| ≤ 4σ on spectrum and energy density against `J_eq(E) = 4πE³/(hc)³ · f_eq(E)`, including νx with g = 4; relabeled leg at α < 1 reaches the same equilibrium with a measured event-count reduction, and a runtime diagnostic shows `κ_a′Δt_c ≤ ξ` in every cell and step
  - notes: equilibration-box background; explicit leg checks spectrum/energy density vs analytic `J_eq` and is buildable independently of the relabeling wiring; the relabeled leg (α<1 with measured event-count reduction and the per-cell `κ_a′Δt_c ≤ ξ` diagnostic) is blocked on it. The spec pairs both legs on one background family — one natural increment. Update 2026-12-17: the relabeling wiring has landed, so neither leg is blocked on it any more. Blocked on the creation-time item instead: deferring transport to the next step biases the steady state at O(κ_a dt). Packets escape at the outer boundary and no source file handles periodicity, so measure far enough inside. If the chosen depth crosses `τ_diff`, do this after the diffusion wiring.

- [ ] `stats-diffusion` benchmark [MCNX-TRP-08/-09/-10, MCNX-VER-07]
  - spec: specs/verification-suite-design.md:255-279 (atom frequency vs `exp(−κ_s′Δt′_rem)`; r̃ moments vs normalized truncated moments; sampled cosθ₂ distribution)
  - tests: parfile + golden stats TSV, |z| ≤ 4σ; compile-time sigma fixtures
  - notes: blocked on the diffusion driver wiring; sigma header + writer + golden per the stats-tier pattern.

- [ ] `trp-overlap-consistency` benchmark [MCNX-TRP-06 overlap half, MCNX-VER-07]
  - spec: specs/verification-suite-design.md:255-279; specs/trapped-regime-treatment.md:182-217
  - tests: parfile(s) + golden stats TSV; end-of-step position and direction distributions of the two populations agree within 4σ
  - notes: blocked on the diffusion driver wiring. Runs pinned just above/below `τ_diff`; statistical comparison of end-of-step position/direction distributions across the two legs. `interactions-fixedseed` covers only the "prelude handoff, regime decision" half.

## Tier 3 — Driver-integration benchmarks and gates

- [ ] `ownership-multibox` benchmark [MCNX-GPU-05 placement clause, MCNX-GPU-06, MCNX-CTX-03]
  - spec: specs/verification-suite-design.md:245; specs/particle-container-and-gpu.md:234-253
  - tests: parfile + golden `mcnux_packet_diag` TSVs at 1e-12; a gated runtime assertion routine that aborts on any placement violation after every step; a golden invocation counter showing one call per (patch, level), never per box or tile; bounded-motion audit per [MCNX-VER-06]: measured maximum cell displacement per step ≤ the derived bound
  - notes: Minkowski, ≥2 boxes per rank (force via small `CarpetX::max_grid_size`), packets crossing box boundaries; an `OK()`-style post-step placement assertion (no `.OK()` call exists anywhere in `MCNuX/src`) and a per-invocation counter proving one call per (patch, level) traversal (not per tile). Variant of `minkowski-freestream`/`escape-freestream`. Bounded-motion audit is vacuous under the current global `Redistribute()` (spec-permitted; sites `mcnux_geodesic.cxx:366`, `mcnux_interactions.cxx:404`, `mcnux_emission.cxx:459`) — document, don't implement local redistribution. One task, not two, despite being cross-listed in two specs' findings; also closes [MCNX-CTX-03]'s matrix row. Update 2026-12-17: the prior "bounded-motion audit is vacuous" reading conflicts with the VER-06 table and the GPU-06 matrix row, which require measured ≤ derived here; implement the measurement, still not local redistribution. The knobs are `CarpetX::max_grid_size_{x,y,z}`; use ≥ 16 cells in the split direction (blocking factor 8).

- [ ] Regrid leg: packets redistribute onto the new hierarchy before the next transport operation [MCNX-GPU-06]
  - spec: specs/particle-container-and-gpu.md:241-253
  - tests: after a regrid (`CarpetX::regrid_every`), the placement check passes, packet count is conserved, and the epoch refresh ran before any transport operation
  - notes: blocked on `ownership-multibox` (reuses its placement assertion). The `GetEpoch()` refresh in `packet_population()` exists but has no test; all current tests are unigrid.

- [ ] `cadence-lag` benchmark: counter and source-tally legs [MCNX-CTX-05, MCNX-HYD-03]
  - spec: specs/carpetx-thorn-integration.md:174-185; specs/verification-suite-design.md:246
  - tests: parfile + golden TSVs at 1e-12: with ODESolvers evolving a trivial state under RK4, `transport_step_count` rises by exactly one per `CCTK_EVOL`; source-tally checksums archived
  - notes: no test outputs `MCNuX::mcnux_transport_diag` as golden data (grep: zero hits) and no test runs ODESolvers with a genuinely evolved variable (`schwarzschild-pt.par:52-54` notes "ODESolvers_Solve only warns"). Build: uniform-sphere/analytic-mode parfile with ODESolvers evolving a (trivial) state so RK4 substeps execute; golden `mcnux_transport_diag` across several iterations proving the counter advances once per `CCTK_EVOL` (4 RHS evals → 1 advance); a step-function fluid-state change at iteration n whose source-term effect appears at n+1 (one-step lag). Counter machinery already exists (`mcnux_cadence.cxx:68-89`, storage always-on `schedule.ccl:36`). Together with ownership-multibox this closes the last two [MCNX-VER-06] binding-table rows. Update 2026-12-17: the step-change leg is BLOCKED on a spec contradiction (see Decisions: "Who injects the fluid step-change"); build the counter and tally legs now and add that leg once decided. Recovery is its own item below.

- [ ] Checkpoint/recovery of the source terms [MCNX-HYD-01, `cadence-lag` recovery leg]
  - spec: specs/hydro-coupling-source-terms.md:127-135,253-254; specs/verification-suite-design.md:246
  - tests: recovering from a checkpoint taken between transport and the partner's read point reproduces the partner-visible source values and the transport counter
  - notes: the variables are checkpointed (`MCNuX/interface.ccl`), but nothing exercises recovery. Check that the initial-time zeroing in `schedule.ccl` does not run on recovery. If the harness cannot express a restart, make it a script gate. Escape tallies are knowingly not persisted.

- [ ] Validity-machinery gate: under-declared access meta-test + pinned poisoning [MCNX-CTX-01/-04, MCNX-HYD-01/-03]
  - spec: specs/carpetx-thorn-integration.md:157-172
  - tests: gate: a test-only routine with a deliberately missing declaration makes the driver abort with a validity error; the same parfile with the switch off runs; the passing leg sets `CarpetX::poison_undefined_values = yes` and `poison_undefined_arrays = yes` explicitly and completes with no validity error
  - notes: both poison parameters default to yes (`CarpetX/param.ccl:7,11`) and no parfile overrides them, so the harness suite already runs poisoned; the missing evidence is that the machinery fires. Shares the script pattern of the extended paramcheck gate.

- [ ] Split-contributor meta-test [MCNX-HYD-03]
  - spec: specs/hydro-coupling-source-terms.md:154-167
  - tests: splitting `MCNuX_SyntheticDeposit` across two scheduled contributors gives the same source terms as `source-zero-add`, to reduction tolerance
  - notes: `MCNuX_SyntheticDeposit` is a single contributor today.

## Tier 4 — Remaining verification, optional capability, hygiene

- [ ] Static audit script, run in CI [MCNX-BLD-01/-05/-06, MCNX-CNV-02/-03, MCNX-RNG-05, MCNX-GPU-07, MCNX-VER-01/-07]
  - spec: specs/build-and-integration.md:97-100,160-176,186-206; specs/verification-suite-design.md:122-131,255-279
  - tests: the script is the test; each check is shown to fail on a seeded violation: exactly two thorns; no `TestMCNuX/test/`; `TestMCNuX` activated only by `MCNuX/test/*.par`; every parfile has a golden dir and the set matches an expected list; no physical constants outside `mcnux_units.hxx`; no stateful AMReX RNG, host particle loops or AoS containers; every committed z value satisfies |z| ≤ 4
  - notes: no committed script enforces these; they hold today only by inspection. New `agent_scripts/*.sh` gate or CI step: sweep committed `*.par` for `TestMCNuX` in `ActiveThorns` outside `MCNuX/test/`; assert `TestMCNuX/test/` absent; assert repo root has exactly the two thorn dirs + documented non-thorn dirs.

- [ ] Ledger closure in every deterministic benchmark that deposits [MCNX-HYD-05]
  - spec: specs/hydro-coupling-source-terms.md:180-192
  - tests: golden `mcnux_ledger_diag` rows with closure at `ledger_rtol = 1e-13`
  - notes: verify-first task. `MCNuX_LedgerClosure` folds `emission_step_audit()` and `interaction_step_audit()` unconditionally (`mcnux_srcterms.cxx:239-250`); paramcheck only forbids synthetic+real mixes (`mcnux_paramcheck.cxx:60-85`), not emission+interactions together. First check whether `interactions-fixedseed.par` already runs `test_ledger_closure` with both `enable_emission` and `enable_interactions` (findings describe it as a mixed emission+scatter+absorb chain with ledger closure — likely already covered). If covered: no-op, check this off. If not: enable `test_ledger_closure` there (re-capture goldens) or add a small combined parfile. Low cost. Update 2026-12-17: the question above is ANSWERED: `interactions-fixedseed.par:83-86` runs emission + interactions with closure on, so that case is covered. What remains is `absorb-smoke`, which deposits with `test_ledger_closure = no`; enable it and capture the extra golden.

- [ ] Null and ν-recovery identities on runtime-created packets [MCNX-PKT-04]
  - spec: specs/packet-representation-and-sampling.md:119-140
  - tests: both identities hold to 1e-14 for every packet created in `emission-fixedseed`
  - notes: today only fixture tetrads are checked, in selftest rows.

- [ ] Background closed-form checks for the `TestMCNuX` writers [MCNX-VER-03, MCNX-VER-04]
  - spec: specs/verification-suite-design.md:160-200
  - tests: at pinned points, to 1e-14: `γ_ij = ψ⁴ δ_ij`, `α(1 + M/2r) = 1 − M/2r`, and the uniform-sphere and equilibration-box values
  - notes: no selftest row covers these; only golden diffs do. MCNuX cannot link TestMCNuX, so read the grid variables and restate the formulas. The matrix files these under `unit-selftest`, which is a Minkowski run; attach a gated check to `schwarzschild-id` / `hydro-sphere-id` instead (see Decisions).

- [ ] Table-mode vs analytic-mode identity check [MCNX-VER-05]
  - spec: specs/verification-suite-design.md:202-232 ("Everything downstream of the coefficient interface … is identical in both modes")
  - tests: the same packets on a matched state with identical coefficient values from each source give identical packet and source diagnostics
  - notes: blocked on both table-consumer items. Analytic opacities are constant in energy, so this needs a single energy or a flat synthetic table.

- [ ] Geodesic substep-cap selftest [MCNX-GEO-04]
  - spec: specs/geodesic-propagation.md:109-116
  - tests: a push needing more than 64 face-aware substeps still consumes exactly `dt`
  - notes: cap at `mcnux_geodesic.hxx:463`, final-substep branch at :492.

- [ ] Build and start without `TestMCNuX` [MCNX-BLD-06]
  - spec: specs/build-and-integration.md:167-176
  - tests: a ThornList omitting `MCNuX/TestMCNuX` configures, builds and starts MCNuX
  - notes: `agent_scripts/build.sh` accepts a ThornList override (`MCNXTHORNLIST`). Use a separate configuration name so the main build is untouched.

- [ ] Configure-time negative gates [MCNX-BLD-02, MCNX-CTX-02]
  - spec: specs/build-and-integration.md:102-108; specs/carpetx-thorn-integration.md:142-148
  - tests: removing CarpetX, and separately WeakLibInterp, from the ThornList makes configuration fail on MCNuX's `REQUIRES` before any compilation
  - notes: pairs with the previous item (same throwaway-configuration mechanism).

- [ ] Tmunu stress-energy contribution [MCNX-HYD-06] (optional capability, default off)
  - spec: specs/hydro-coupling-source-terms.md:193-225
  - tests: selftest rows per the [MCNX-HYD-06] matrix row (one-packet closed form, uniform/linear `q`-field exactness, vertex-total identity); a small golden benchmark outputting `eTtt/...` for a fixed synthetic packet set; existing goldens unchanged with the parameter off
  - notes: entirely unimplemented — no `REQUIRES TmunuBaseX`, no writer, no schedule entry, no parameter (repo-wide grep confirms; only a forward-looking comment `mcnux_selftest.cxx:35`). Scope: `REQUIRES TmunuBaseX` in configuration.ccl, enable parameter default off, routine `IN TmunuBaseX_AddToTmunu` computing per-cell `q_{μν}` from the live packet population (needs `p_μ`, `p_t = −α²p^t + β^i p_i`, `√γ α`; population accessors owned by `mcnux_geodesic.cxx`) with the 8-point cell-to-vertex average into `eTtt/eTti/eTij`. Diagnostic-grade either/or capability only — the partner double-counting protocol is an explicitly deferred spec open question (:330-336).

- [ ] Stale-comment cleanup
  - spec: specs/rng-and-statistical-acceptance.md:94-104
  - tests: build passes; all goldens unchanged
  - notes: `mcnux_stats.hxx` (:17-21, :61, :105-106) and `mcnux_selftest_stats.cxx` (:58-59) still call the spec's hex gloss of the primary seed wrong; the spec now reads 0x4D474E58 and is correct. Purity citations in `mcnux_rng.hxx` (:35, :193, :369) cite RNG-06 where the pure-function rule is RNG-05.

## Decisions & non-blocking spec items

- **Who injects the fluid step-change in `cadence-lag`?** (owner decision; blocks only that leg) [MCNX-VER-06] requires a fluid step-change at iteration n, but [MCNX-VER-02] limits `TestMCNuX` to analytic initial data and [MCNX-HYD-07] forbids MCNuX from writing HydroBaseX variables. Recommended: amend VER-02 to allow one gated, test-only evolution-time fluid writer in `TestMCNuX`.
- **Creation-time semantics** (owner may override): implemented as the specs state (partial-step transport from `t_create`). Reverting to full-push-next-step would need amendments to PKT-03, INT-02 and TRP-06.
- **Tables in CI** (owner decision): CI has no weaklib tables, so the table gates run only in the sandbox unless tables are provisioned there.
- **Table-mode equilibration** (owner decision): the OPA spec treats the equilibration box as the arbiter of its table assumptions, while [MCNX-VER-05] defines that benchmark in analytic mode. No task until a table-mode version is requested.
- **Packet-id bit 63** (spec-repair candidate): [MCNX-GPU-04] says bit 63 of `idcpu` is never set, but AMReX sets it on every live particle; the code correctly checks the repacked key `(cpu << 39) | id` (comment near `mcnux_interactions.cxx:551`). Reconcile the GPU-04 and PKT-05 wording; no code change.
- **Background checks' home** (spec-repair candidate): the VER-03/-04 matrix rows say `selftest`, but `unit-selftest` is a Minkowski run that never activates `TestMCNuX`.
- **Minor spec wording:** CNV-04 asks for 1e-14 agreement with 10-digit pinned values (the code uses 1e-9 for that comparison); CNV-03 counts five defining constants while the OPA spec adds h.
- Recovery-leg expressibility: whether checkpoint/recovery in the `cadence-lag` benchmark is expressible in the Cactus test harness or must be a non-harness gate — resolve at task time.
- `stats_seed_secondary` (20260730) remains unconsumed; the spec frames it as optional non-golden cross-checks (`verification-suite-design.md:493`). Decision: leave unexercised, no task.
- [MCNX-INT-05] "coefficient provenance parity" selftest row (specs/verification-suite-design.md, coverage matrix): not present, and event-side κ comes from a single call site, so the two cannot diverge. The linter is specified to enforce requirement ids ([MCNX-VER-08]), not row names. No task.
- Not scheduled, because the specs defer them: NES/Pair/Brem rates, the β-dependent α bound, subcycling, cross-patch transfer, packet-count control. Host/device bitwise checks on real GPU hardware ([MCNX-RNG-01]) wait for a GPU runner; CI only compiles GPU builds.

## Discovered since last plan

- [ ] End the interaction episode loop when a packet leaves the domain [MCNX-GPU-05, MCNX-HYD-05, MCNX-INT-02]
  - spec: specs/particle-container-and-gpu.md ([MCNX-GPU-05] escapes); specs/hydro-coupling-source-terms.md ([MCNX-HYD-05] closure)
  - tests: packets created or seeded next to the outer face with interactions on are tallied as escapes at the crossing, with no event or deposit outside the domain; `lg_residual / lg_gross` <= 1e-13 on all five channels in both the driver and the emission remainder pass; each golden that moves is re-captured and explained
  - notes: present before the creation-time change (the loop at d436f25 is the same code), but that change also reaches it through the remainder pass. After a CellExit through the outer face, `EpisodeAdvance` (`mcnux_advance.hxx`) starts another episode in the ghost cell; an event there deposits where the closure sum does not look, and the packet can scatter back in or be absorbed instead of escaping. Measured residual/gross: 0.69 on L (driver only, beam at x=0.95); 1-3% for ~1700-2000 packets created in a corner cell, where the absorption run aborts. Likely fix: leave the loop once `outside_domain(x)` holds after the segment. Deposits into a neighbouring box's ghost cells on multi-box grids look like the same problem; untested (see `ownership-multibox`).

- [ ] Make `lg_pass` able to fail on the momentum channels [MCNX-HYD-05]
  - spec: specs/hydro-coupling-source-terms.md ([MCNX-HYD-05] closure criterion)
  - tests: a packet-scale (~1e-59) imbalance of 2% on P^t or P_i is reported as a failure; balanced and zero-activity cases still pass; all existing runs still close
  - notes: present before the creation-time change. `ledger_eps0 = 1e-30` (`mcnux_srcterms.hxx:174`) floors the denominator while code-unit packet momenta are ~1e-59, so only the L channel can fail in real-packet runs. Check whether the spec pins the floor; if so, repair the spec in the same task. Until fixed, judge closure from `lg_residual / lg_gross`. Selftest rows in `mcnux_selftest_srcterms.cxx:119-124` use the constant. Do before "Ledger closure in every deterministic benchmark that deposits".

- [ ] Add `creation-remainder-freestream` / `creation-remainder-episodes` to the benchmark table [MCNX-VER-06]
  - spec: specs/verification-suite-design.md ([MCNX-VER-06] table)
  - tests: `bash specs/tools/validate_specs.sh` passes with both benchmarks listed and mapped to MCNX-PKT-03 / MCNX-INT-02
  - notes: spec-only edit (`ralph-spec-author`). In this pair no surviving packet crosses a cell face; face crossings within the remainder are exercised only by its escapers and by `interactions-fixedseed` / the trp pair.
