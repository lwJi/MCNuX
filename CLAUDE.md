# MCNuX

## Mission

MCNuX is a GPU Monte Carlo neutrino transport code implemented as a Cactus thorn on the CarpetX driver, with transport packets carried by the AMReX particle module and weak-interaction opacities/EOS quantities evaluated through the WeakLibInterp library. The canonical mission and correctness contract is `specs/README.md`; the 12 coded specs under `specs/` are the acceptance source of truth, and `specs/README.md` governs on any conflict. The build is driven by a Ralph loop reading `TODO.md`.

## Layout

- `specs/` — the spec corpus: `README.md` (canonical) + 12 coded leaf specs; `specs/tools/validate_specs.sh` is the corpus linter.
- `MCNuX/` — the production thorn: `interface.ccl`, `param.ccl`, `schedule.ccl`, `configuration.ccl` (`REQUIRES CarpetX WeakLibInterp Loop`), `src/` (source root; flat, shared code is the `mcnux_*.hxx` headers — see Source map), `test/` (the only test location — see Testing).
- `TestMCNuX/` — the sibling test thorn (initial-data writers for benchmarks). `INHERITS: ADMBaseX HydroBaseX`, so every parfile activating it must activate both. Its `param.ccl` EXTENDS ADMBaseX/HydroBaseX keyword parameters cross-repo (`"Schwarzschild"`, `"uniform sphere"`, `"equilibration box"`). Ships no `test/` dir ([MCNX-BLD-05]); the parfiles that activate it live under `MCNuX/test/` ([MCNX-BLD-06]) and, for the script gates, `agent_scripts/gates/`.
- `agent_scripts/` — `build.sh`, `test.sh`, `gate_paramcheck.sh` + `gates/*.par`, `sandbox/` (`setup.sh`, `mcnux.th` pinned ThornList, `README.md`), `ci/` (GitHub Actions helpers, never run locally).
- `.github/workflows/ci.yml` — CI: spec validation, CPU build + harness + paramcheck gate, GPU compile-only builds.
- `TODO.md` — the durable build plan (written by the plan orchestrator only).
- `.research/` — transient plan-loop findings; regenerated every plan run.
- Reference checkouts are siblings: `../amrex`, `../warpx`, `../CarpetX`, `../WeakLibInterp` (flesh only inside the sandbox).

## Source map

One line per file; read the file itself for signatures and details. Shared headers live flat in `MCNuX/src/`, named `mcnux_*.hxx`, contents in `namespace MCNuX`.

Headers:

- `mcnux_units.hxx` — pinned constants, unit conversions, species enumeration.
- `mcnux_rng.hxx` — Philox4x32-10 stateless counter-based RNG.
- `mcnux_particles.hxx` — pure-SoA `PacketContainer`; declares the packet-population accessors owned by `mcnux_geodesic.cxx`.
- `mcnux_opacity.hxx` — WeakLibInterp call-boundary wrappers.
- `mcnux_tetrad.hxx` — inverse metric, null closure, tetrad construction.
- `mcnux_trp.hxx` — trapped-regime opacity relabeling map + α-selection rule (`alpha_select`, `TrpParams`, and `effective_alpha()`, the only place runtime code takes α from; runtime glue `trp_params_from_parameters()` lives in `mcnux_coefficients.cxx`).
- `mcnux_srcterms.hxx` — exchange-ledger arithmetic + closure audit (`LedgerAudit`/`ledger_closure`, shared `synthfix` synthetic event list).
- `mcnux_coefficients.hxx` — source-agnostic coefficient interface, analytic Kirchhoff-form formulas, table-vs-analytic dispatch.
- `mcnux_table_coeffs.hxx` — baseline table-source coefficient assembly + νx dataset mapping; owns `elastic_opacity()` (the Iso dataset is a kernel moment Φ₀ in cm⁻¹ MeV⁻², never an opacity: κ_s = 4πE²Φ₀).
- `mcnux_table_range.hxx` — table-range policy: clamping with counters, table-derived transparency floor, `RangedTableCoefficients` wrapper.
- `mcnux_table_load.hxx` — host bundle of the three baseline weaklib tables (`host_baseline_tables()`) and its structural validators (`table_defect`).
- `mcnux_table_residency.hxx` — host-to-device mapping of the baseline tables: `HostTableViews`, `ResidentBaselineTables`, and `resident_table_coefficients()`, the accessor runtime table consumers use (requires a clamp-counter pointer; aborts when nothing is resident); `resident_energy_nodes()` gives the file's linear-MeV energy nodes bitwise.
- `mcnux_clamp.hxx` — clamp-counter aggregation ([MCNX-GPU-11]): slot order E, rho, T, Ye, `fold_clamp_counters()`, `clamp_run_tally()` decl; header comment holds the recipe for table consumers.
- `mcnux_synth_tables.hxx` — shared synthetic baseline tables (no production files needed), pinned clamp/floor probes with expected counts, `evaluate_probes()`, `poison_host_content()`.
- `mcnux_geodesic.hxx` — geodesic push: metric snapshot/gather, RK4 step; `geodesic_step_cellwise` takes the excursion bound and returns an `ExcursionCheck`; `CheckedVertexGather` checks each stage position of an unpinned RK4 step.
- `mcnux_interactions.hxx` — interaction-time draw, fluid-frame energy ν, episode competition, episode draw-map wrappers.
- `mcnux_emission.hxx` — emission pure functions: count law with floor/Bernoulli remainder, bin-center energy/weight, `K_cell` packing + capacity guard, creation RNG draw map (`draw_k_creation_*`), bin-integrated-eta bridge.
- `mcnux_fluid.hxx` — cell-centered HydroBaseX fluid-state gather (`CellFluidGather`/`FluidSample`, containing-cell, no sub-cell interpolation) + Valencia v^i→u^μ lift.
- `mcnux_stats.hxx` — 4σ statistical-acceptance reduction; pinned seed and packet-count constants.
- `mcnux_stats_emission.hxx` — benchmark-owned analytic sigma formulas for the stats-* tier (Bernoulli-sum, uniform mean/second-moment, isotropy cosθ/φ); sigmas never live in `mcnux_stats.hxx`.
- `mcnux_stats_beam.hxx` — benchmark-owned stats-beam sigma formulas: Beer-Lambert `p_transmission`, binomial count variance/sigma.
- `mcnux_stats_scatterbox.hxx` — benchmark-owned stats-scatterbox Poisson sigma formulas (`var_poisson_mean` = λ/n, `var_poisson_variance` = (λ+2λ²)/n) + ℓ_path/memorylessness doc; isotropy sigmas are reused from `mcnux_stats_emission.hxx`.
- `mcnux_stats_writer.hxx` — shared CCTK-free stats-writer scaffold `StatsDiagView` (four diag columns + nrows, `zero_fill()`/`put()`), consumed by all stats-* writers.
- `mcnux_gather.hxx` — shared runtime gather/walk helpers (metric/hydro group lookups, `make_gather`/`make_fluid_gather`, `for_each_packet_tile[_raw]`, shared `fill_packet_diag`, `SourceWriteScopes` — its holder calls `fold_ghosts()` once, after its last deposit, so deposits past a box face reach the owning cell; `ExcursionGuard`, the per-mover holder of the motion bound: bound per starting box from `CarpetX::nghostzones` minimized over the metric, hydro and source groups, owner of the step record, `fold()` called right after the mover's last kernel, before `fold_ghosts()`/`Redistribute()`); includes CarpetX's public `<carpetx.hxx>` itself.
- `mcnux_deposit.hxx` — shared atomic source-term deposition ([MCNX-GPU-02] idiom): `SourceViews` + `deposit_delta` via `Gpu::Atomic::AddNoRet`.
- `mcnux_advance.hxx` — the only copy of the per-packet advance, shared by push, episode driver and emission remainder pass: `FreeStreamAdvance`, `EpisodeAdvance` (time budget `dt_start` is separate from the full-dt deposit normalization), `tally_and_remove_escape`, audit/escape fold declarations, `max_episodes_per_step` (reachable: about `kappa_s[code]*dt` episodes per step; reaching it with time left is fatal via audit slot 15); both functors carry mandatory trailing members `xbound`, `exc_ptr` (the excursion bound and its step record) that every construction site (four) must pass: an omitted one is silently null and the kernel dereferences it.
- `mcnux_eventlog.hxx` — per-packet event log: row layout (one row per episode), `EventLogSink` (null row pointer = off), `make_event_row`, constexpr per-row draw-map audit `event_row_violation`; `EpisodeAdvance::ev` is its only writer, and every `EpisodeAdvance` construction site must pass the sink.
- `mcnux_excursion.hxx` — per-step packet motion bound ([MCNX-GPU-05] excursion clause): `ExcursionBound`, `excursion_cells`/`excursion_allowance`, the one classifier `classify_cell`/`classify_position` (Within / Escape / Violation, escape test on the cell center), `record_excursion`, `fold_excursion_guard` decl. Includes `<AMReX_Extension.H>` before `<AMReX_GpuAtomic.H>` (the latter does not compile on its own).
- `mcnux_escape.hxx` — escape-tally arithmetic ([MCNX-GPU-05]): species-major `escape_slot` map, half-open `outside_domain` predicate, `EscapeTally`, `escape_run_tally()` decl; header comment pins the storage-surface decision and the p^t/last-in-domain-anchor energy convention (escapes never join the ledger closure).

Compiled sources:

- `mcnux_paramcheck.cxx` — PARAMCHECK guards: subcycling, periodic domain with transport active (CarpetX switches read through the `SHARES: Driver` block of `param.ccl`; `periodic_x/y/z` default to yes, so only `periodic && periodic_<d>` means periodic), parameter-combination checks.
- `mcnux_cadence.cxx` — transport cadence group.
- `mcnux_coefficients.cxx` — parameter glue: coefficient-source selection and analytic params from `param.ccl` arrays.
- `mcnux_table_load.cxx` — once-per-run table load at PARAMCHECK (`MCNuX_LoadTables`; needs `opacity_source="table"` plus a consumer or `test_table_load`), owner of the host bundle, which is uploaded and released before the routine returns.
- `mcnux_table_residency.cxx` — once-per-run device upload and owner of the resident tables (released via `amrex::ExecOnFinalize`); `MCNuX_TableResidencyCheck` (bitwise parity over real packets; needs the table source, `test_table_load` and `test_synthetic_packets`); also the production-table κ_s magnitude check (`check_elastic_magnitude`).
- `mcnux_clamp.cxx` — cumulative clamp-tally owner; `MCNuX_ClampDiag` (gated `test_clamp_diag`, writes `mcnux_clamp_diag`) and `MCNuX_ClampFixture` (gated `test_clamp_fixture`).
- `mcnux_synth_tables.cxx` — builder of the synthetic tables.
- `mcnux_srcterms.cxx` — source-term zeroing + synthetic-deposit contributor + `MCNuX_LedgerClosure` diagnostic (rank-local unigrid `amrex::ReduceSum` grid reduction, gated `test_ledger_closure`, writes `mcnux_ledger_diag`).
- `mcnux_geodesic.cxx` — runtime packet-population owner (lazy per-patch containers), synthetic-packet seeding fixture, deterministic beam seeder (`MCNuX_SeedBeamPackets`, gated `test_stats_beam`), deterministic scatterbox lattice seeder (`MCNuX_SeedScatterboxPackets`, gated `test_stats_scatterbox`), geodesic push scheduled `IN MCNuX_TransportStep` (two disjoint schedule blocks: the synthetic fixture, and emission-only runs `enable_emission && !enable_interactions`; its `fill_packet_diag` is gated on `test_synthetic_packets`), fluid-gather diagnostic routine (`MCNuX_FluidGatherDiag`, gated `test_fluid_gather`).
- `mcnux_interactions.cxx` — runtime episode driver (`MCNuX_EpisodeDriver`, gated `enable_interactions`, IN MCNuX_TransportStep): per-packet episode loop with frozen kinematics, scattering event application via `scatter_redraw` + C2 deposit, absorption event application (full-content `absorption_delta` deposit + `make_invalid`-then-`Redistribute` removal, id values retired, 16-slot audit incl. absorption count and the episode-cap count; `fold_episode_audit` aborts when a packet reaches `max_episodes_per_step` with time left in the step, for both the driver and the emission remainder pass), `interaction_step_audit()` owner; also owns `MCNuX_IdContractCheck` (gated `test_id_contract`, the runtime [MCNX-GPU-04] id-contract guard on repacked logical keys); documents the driver-local cell-boundary conventions (direction-aware entry adjustment, 4·eps exit-bound inflation); also owns `MCNuX_StatsBeam` (gated `test_stats_beam`, writes `mcnux_stats_beam_diag`: transmitted-count binomial check + exact count closure); also owns `MCNuX_StatsScatterbox` (gated `test_stats_scatterbox`, writes `mcnux_stats_scatterbox_diag`: Poisson count mean/variance + post-scatter isotropy moments + exact packet closure, fed by a pointer-gated per-step device buffer in the episode driver).
- `mcnux_emission.cxx` — runtime emission/creation loop (`MCNuX_Emission`, gated `enable_emission`, IN MCNuX_AddToSourceTerms): count pass → id reservation → SoA append fill pass, C2 deposit + `emission_step_audit()` owner, energy bins (table grid nodes as bin edges in table mode, {5, 15, 25} MeV in analytic mode; table mode needs `E_p` of order 1e50 MeV, and the count pass aborts on an unrepresentable packet count), emission diag routine (gated `test_emission`); also owns `MCNuX_StatsEmission` (gated `test_stats_emission`, the stats-tier 4σ writer: per-species device accumulator → `mcnux_stats_diag` estimate/expected/sigma/z rows via `MCNuX::zscore`, incl. the RNG-uniformity rows).
  It also transports each new packet from its creation time to the end of the step (remainder pass over the new slots, before `Redistribute()`) and writes `mcnux_creation_diag` (gated `test_emission`). `interaction_step_audit()` is reset only by the episode driver; emission accumulates into it. Also owns `MCNuX_TrpAlphaDiag` (gated `test_trp_alpha_diag`, writes `mcnux_trp_alpha_diag`: per-cell check of the α-selection rule).
- `mcnux_excursion.cxx` — `fold_excursion_guard`: the fatal abort naming the packet count, `G_d`, direction and mover.
- `mcnux_escape.cxx` — cumulative escape-tally owner: TU-local `escape_run_tally()` (fed by always-on detection/`make_invalid` removal at the geodesic-push, episode-driver and emission-remainder sites) + `MCNuX_EscapeDiag` writer (gated `test_escape_tallies`, writes `mcnux_escape_diag`).
- `mcnux_eventlog.cxx` — per-step event record (reset only by `MCNuX_EpisodeDriver`, filled by `fold_event_log` from the driver and the emission remainder pass) and `MCNuX_EventLog` (gated `test_event_log`, writes `mcnux_event_log`, aborts on any draw-map, elasticity or weight/species violation).
- `mcnux_selftest.cxx` / `mcnux_selftest.hxx` / `mcnux_selftest_<domain>.cxx` — runtime selftest battery: core row table and ordered appender sequence in the first, shared machinery and appender declarations in the header, check code in the per-domain files.
- `stub.cxx` — compile-time selftest aggregation point.

`TestMCNuX/src/`:

- `schwarzschild.cxx` — isotropic Schwarzschild metric/lapse writers (vertex-centered).
- `hydro_profiles.cxx` — piecewise (ρ, T[MeV], Yₑ) hydro-profile writer (cell-centered, plus staggered `Avec` loops).

## Idioms & invariants

- Packet operators walk tiles via `for_each_packet_tile` + `amrex::ParallelFor` — never `loop_all_device` for packets. Grid functions use `loop_all_device` from `loop_device.hxx` with the field's centering (`<1,1,1>` ccc, `<0,0,0>` vertex).
- Table consumers use `RangedTableCoefficients`, never the bare `BaselineTableCoefficients` assembly.
- The selftest index→name row table in `mcnux_selftest.cxx` is APPEND-ONLY; new checks go in a per-domain `mcnux_selftest_<domain>.cxx` with its appender declared in `mcnux_selftest.hxx`.
- Every shared header is `#include`d from `stub.cxx` so its static_asserts run on every build.
- CarpetX is reached only through its public API header `<carpetx.hxx>` (`CarpetX::num_patches/num_levels/geometry/data/write`; contract in `../CarpetX/agent_docs/carpetx-public-api.md`) — its internal headers `#error` outside the CarpetX thorn. `mcnux_gather.hxx` holds the shared wrappers (`level_handle`, `group_data`).
- A level/global-mode routine that writes a grid function through its MultiFab holds a `CarpetX::write` scope (`SourceWriteScopes` for the source terms) and declares `READS:` but NO `WRITES:` on that group in `schedule.ccl` — the driver refuses a write scope while the scheduler's own `WRITES:` scope is open. Local-mode `loop_all_device` writers keep `WRITES:`.
- The packet container owns a copy of each patch's grid layout (CarpetX keeps its AmrCore private); `packet_population()` refreshes it and redistributes when the driver's `GetEpoch()` moves. The regrid path has no benchmark yet (all tests are unigrid).
- The `mcnux_packet_diag` grid array is the per-packet golden observable for transport tests; `mcnux_fluid_diag` is its analogue for the fluid-state gather.

## Testing

- `MCNuX/test/` is the Cactus test home: `test.ccl` (`NPROCS 1`), `<name>.par` parfiles, `<name>/` golden dirs. Current tests: `unit-selftest`, `source-zero-add`, `minkowski-freestream`, `schwarzschild-id`, `hydro-sphere-id`, `hydro-sphere-gather`, `emit-smoke`, `interactions-fixedseed`, `absorb-smoke`, `emission-fixedseed`, `schwarzschild-pt{,-dt2,-dt4}`, `stats-emission`, `escape-freestream`, `trp-alpha-limit-{explicit,relabeled}`, `trp-alpha-select`, `stats-beam`, `stats-scatterbox`, `creation-remainder-{freestream,episodes,escape}`, `emission-persist-freestream`, `clamp-diag`, `escape-episodes`, `ghost-fold-{driver,emission}-{onebox,twobox}` (both goldens of a pair are the one-box capture; never recapture from the two-box run). `interactions-fixedseed` and the `trp-alpha-limit` pair also carry `mcnux_event_log` goldens; the relabeled copy is a byte copy of the explicit capture.
- Golden TSVs are copied verbatim from sandbox harness runs, never hand-authored. Harness discovery: a `test/<name>.par` is only runnable once its golden dir `test/<name>/` exists; the first run against an empty golden dir is the capture step (vacuous "0 files identical").
- Parfile requirements: every MCNuX parfile needs `Cactus::presync_mode = "mixed-error"` and both `ADMBaseX` and `HydroBaseX` in `ActiveThorns` (MCNuX `INHERITS: ADMBaseX HydroBaseX`); runs that read the metric also need `ODESolvers` active (ADMBaseX initial data is scheduled only `IN ODESolvers_Initial`).
- CarpetX/AMReX rejects domains < 8 cells per direction (blocking_factor); off-origin test boxes must set `IO::out_{x,y,z}line_*` inside the domain.
- Benchmark parfiles set `IO::out_dir = $parfile`, `IO::out_fileinfo = "axis labels"`, `IO::parfile_write = no`, `CarpetX::out_metadata = no`.

## Build & run

- Build: `./agent_scripts/build.sh` from the repo root, inside the sandbox only (needs `$CACTUSX`/`$ETKCFG`, set by `agent_scripts/sandbox/setup.sh`; arrangement symlinks must exist). Incremental rebuilds take seconds. After a reverted/discarded task, stale objects can linger in `$CACTUSX/configs/mcnux/build/MCNuX/` (e.g. `.cxx/.cxx.d/.cxx.o` for deleted sources, or `.cxx.d` dependency files still naming a deleted/renamed *header* — "No rule to make target") and break the build — remove them (or clean-rebuild the thorn) before diagnosing further. A second stale-object mode: an OOM-killed `cc1plus` (heavy CarpetX TUs under parallel make) can leave a *truncated* `.o` that make treats as up-to-date, causing undefined-reference link failures on retry — find with `find $CACTUSX/configs/mcnux/build -name '*.o' -size -4k`, delete, rebuild.
- Tests: `./agent_scripts/test.sh` (Cactus regression harness, sandbox only). Single test, from `$CACTUSX`: `CCTK_TESTSUITE_RUN_TESTS="MCNuX/<name>" make mcnux-testsuite PROMPT=no` (overwrites the suite's `summary.log`). Compile-time selftests (static_asserts in shared headers) run on every build via `stub.cxx`.
- Non-harness gates: `./agent_scripts/gate_paramcheck.sh` (sandbox only, after `build.sh`) — exact-criterion check for deliberately-aborting runs the harness cannot express; each `gate_case` entry pairs an aborting parfile with a valid twin differing in one parameter line; several abort parfiles can share one valid twin through `abort_case`; the `periodic_transport_{abort,ok}` pair (twin key `CarpetX::periodic`) needs no tables; evolution-time aborts use `runtime_gate_case` (the `episode_cap_{driver,remainder}_{abort,ok}` pairs and the `excursion_bound_{push,driver,remainder}_{abort,ok}` pairs with twin key `CarpetX::dtfac`, no tables needed; matched on the stderr error text only, since stdout INFO lines of the aborting step can be lost); a twin key containing brackets is passed regex-escaped (`'MCNuX::kappa_s0\[0\]'`); the table-load cases and the table-mode interactions, emission and relabeled-scheme runs (TSVs under `$CACTUSX/GATE/mcnux/`) need the production tables and are reported as skipped when those are absent; parfiles in `agent_scripts/gates/*.par`, logs at `$CACTUSX/GATE/mcnux/<parfile name>.log`, never in the repo.
- Spec-corpus linter: `bash specs/tools/validate_specs.sh` from the repo root, sandbox only (no build needed) — the `flesh/` reference root resolves solely through `MCNX_FLESH_ROOT`, persisted by `agent_scripts/sandbox/setup.sh`; outside the sandbox every `flesh/...` citation check fails spuriously (environment defect, never a corpus defect).
