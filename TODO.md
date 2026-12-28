# TODO — MCNuX build plan

Current state: the thorn is largely built — 31 harness tests, 33 gate parfiles and 199 selftest rows exist, and static research found no functional defect in implemented code. What remains is one missing physics block (trapped-regime diffusion, TRP-06..10), one optional capability (HYD-06 Tmunu), seven binding benchmarks absent from `MCNuX/test/` (`trp-diffusion-fixedseed`, `stats-diffusion`, `trp-overlap-consistency`, `stats-equilibration-explicit`, `stats-equilibration-relabeled`, `ownership-multibox`, `cadence-lag`), a set of matrix-named selftest rows and gates, and optional hardening. This plan was authored with no prior `TODO.md` (no carried notes); every status below comes from static reading — nothing was built or run.

## Standing facts every item inherits

- **Confirm the baseline before the first increment:** `./agent_scripts/build.sh`, `./agent_scripts/test.sh` (31/31), `./agent_scripts/gate_paramcheck.sh`, `bash specs/tools/validate_specs.sh`. No "implemented + tested" claim in this plan has been executed.
- Abbreviations: `VSD` = `specs/verification-suite-design.md`, `GP` = `agent_scripts/gate_paramcheck.sh`, `SCH` = `MCNuX/schedule.ccl`, `src/` = `MCNuX/src/`.
- **Selftest rows:** the name table is APPEND-ONLY (`src/mcnux_selftest.cxx:28-37`); new checks go in a per-domain `mcnux_selftest_<domain>.cxx` with the appender declared in `src/mcnux_selftest.hxx:95-123`; each append bumps the SIZE at `MCNuX/interface.ccl:61` and requires recapturing the `unit-selftest` golden. 228 of 256 slots are used (`src/mcnux_selftest.hxx:47`; next append point is row 228, after `append_diffusion_uniforms_rows`); the remaining row tasks need roughly 30. NaN cases are runtime rows, never `static_assert`.
- **New harness tests:** the seven absent benchmarks are already named in the VER tables (VSD:240-264, :301-313), so adding them needs no spec edit. Any other new harness test must be listed in the VER table in the same change (VSD:287-289) — tasks flagged "VER row"; who edits `specs/` for that is decision D12.
- **Goldens** are copied verbatim from sandbox harness runs; after adding an output, check the identical-file count rose (2 per golden file). A benchmark whose golden would move under a new default should pin the parameter in its parfile rather than be recaptured.
- **Do not tighten `rtol_pinned = 1e-9`** (`src/mcnux_units.hxx:35-44`) to the spec's 1e-14 — the static_asserts would fail (spec-repair S1).
- **Dependency chains:** T03 → T09; T04, T05 → T08 → T09; T06, T07 → T09 → T10, T11; T12 → T13 (T09 before T13's capture); T14 → T15; T16 → T17, T18, T19; T20 → T21, T22; T23 → T24.
- **Consolidate, don't duplicate:** stats plumbing (`zscore`, `StatsDiagView`, sigma headers) for T10–T13; gate helpers `gate_case` (`GP:208`), `runtime_gate_case` (`GP:216`), `check_repeatable` (`GP:399-404`) for T29, T32, T36, T44, T22a; the alternate-configuration build hook for T30, T31; a `TestMCNuX` velocity option for T38, T48; one gated diag table for T14, T15; the guard's excursion measurement shared by abort and audit in T17.

## Tier A — Backpressure integrity (small, do first)

- [x] T01 — Harness discovery floor: make `agent_scripts/test.sh` fail when tests are not discovered
  - spec: specs/build-and-integration.md (BLD-05), specs/verification-suite-design.md (VER-01; discovery rule VSD:347-354)
  - tests: `test.sh` exits nonzero when the harness ran zero tests; exits nonzero when the number of tests run is below the number of `MCNuX/test/*.par` files (so a missing golden dir fails); fails if a harness test dir exists outside `MCNuX/test/` (e.g. `TestMCNuX/test`); passes on the current tree at 31/31. Programmatic.
  - notes: DONE. `agent_scripts/test.sh` now (a) fails before `make` if any `<repo>/*/test` dir other than `MCNuX/test` exists, (b) removes the stale `summary.log` before the run, (c) fails unless the passed count is numeric, nonzero, and both the total and the `(from MCNuX)` passed entries are ≥ the `MCNuX/test/*.par` count (`<`, so other ThornList thorns' tests neither mask nor trip it). Verified with 15 checks: real run 31/31 (the harness baseline is now executed, not just a file count; build, gates and spec linter baselines remain unexecuted), real zero-test and single-test runs via `CCTK_TESTSUITE_RUN_TESTS`, and throwaway `mktemp` fixtures with canned summaries (nothing committed). Summary format: `Number of tests passed` includes tolerance-only passes (the two `ghost-fold-*-twobox` tests); passed tests are listed as `<test> (from <Thorn>)` under `Tests passed:`. Consequences: `test.sh` fails under an exported `CCTK_TESTSUITE_RUN_TESTS`; a new parfile needs its (possibly empty) golden dir before `test.sh` passes. CI (pinned CarpetX ref) was not exercised.

- [x] T02 — Gate script: strict mode for skipped table cases
  - spec: specs/verification-suite-design.md (VER-06 gate rules, VSD:266-285); specs/particle-container-and-gpu.md (GPU-08/10/11 gates)
  - tests: default behaviour unchanged (skips reported, exit 0 when all run cases pass); with a strict switch set and tables absent, the script exits nonzero and names each skipped case; with tables present all table cases run and the summary states run and skipped counts. Programmatic.
  - notes: DONE. `MCNX_GATE_STRICT=yes ./agent_scripts/gate_paramcheck.sh` (strict only for exactly `yes`; unset or any other value is default) names each skipped table case on its own `✗` stderr line and exits 1; the summary line `- gate cases: <n> run, <m> skipped` is printed in every mode (23/10 without tables, 33/0 with them; run count = distinct parfiles launched, recorded in `run_case`, so a pair rejected early by `check_twins` lowers it). The 10 table case names live in one hand-maintained `table_cases` list that must track the tables-present arm. Verified with 56 checks against pre-edit baselines in both table states: default output differs by the one counts line only; strict with tables present is byte-identical to default. Tables absent was simulated with `HOME` pointed at an empty temp dir (works for Cactus/MPI startup). The gate baseline is now executed: all 33 cases pass with the production tables present in the sandbox (about 6 s). Not exercised: a run-case failure combined with strict skips (two independent final messages). CI is untouched and must not set the switch (no tables there); whether CI can ever run these cases is still decision D11. Protects T09 — run the gate strict there.

## Tier B — Trapped-regime diffusion (TRP-06..10), the only missing physics block

- [x] T03 — INT-05 coefficient-provenance parity: factor the coefficient step out of the episode functor and check it
  - spec: specs/neutrino-matter-interactions.md (INT-05, :156-163); matrix VSD:417
  - tests: appended selftest row(s): at a pinned set of (species, E, fluid-state) points, in analytic mode and with the synthetic tables, the κ_a and κ_s used by the event-side draw (the primed values when relabeling is selected) equal the coefficient-interface value at the episode cell bitwise; a non-finite coefficient stays fatal; all existing harness goldens and gates unchanged (the refactor is behaviour-neutral). Programmatic.
  - notes: DONE. The coefficient step is now `episode_coefficients()` (returns `EpisodeCoefficients`: `kappa_a_samp`, `kappa_s_samp`, non-finite flag) in `src/mcnux_advance.hxx`, next to `EpisodeAdvance`; the functor makes exactly one call, keeps the atomic add on audit slot 14 and gained no member. One `evaluate_coefficients` per episode (a second would double the gates' clamp counts); the explicit branch has zero added FP ops. Rows 199..203 in the new `src/mcnux_selftest_provenance.cxx` (analytic/table × explicit/relabeled, plus the non-finite flag), SIZE now 204. Each row runs helper and interface reference in one `ParallelFor` kernel and compares bit patterns on the host; relabeled rows fail unless α < 1 (from the rule and from the override) and α = 1 both occurred; no FMA mismatch appeared, no tolerance used. The relabeled reference is the same `effective_alpha` + `relabel` composition, so those rows guard the wiring, not the map (rows 66..70, 162..165 do that). Row 203 uploads synthetic tables with NaN in the values only (`poison_host_content` also poisons the axes, so it was not used). Verified: build; `unit-selftest` recaptured with rows 0..198 byte-identical; `test.sh` 31/31 with no other golden changed; strict gate 33 run / 0 skipped; a temporary mutation (swapped primed mapping, κ_s dropped from the predicate) failed rows 200, 202, 203. Not covered: the abort itself (slot 14 → `CCTK_VERROR` chain, untouched, cannot run in the battery); an eta-only non-finite case; the non-finite predicate is Table-only, so "stays fatal" holds for the table source only (see N02). T09 should edit `episode_coefficients()`, not the functor body.

- [x] T04 — Diffusion displacement law, pure math (TRP-08)
  - spec: specs/trapped-regime-treatment.md (TRP-08, :219-247)
  - tests: F matches the closed form at pinned x to 1e-14, F(0) = 0, F nondecreasing; over a pinned sweep of (κ_s′Δt′_rem, P) on the continuous branch the inverted r̃ has absolute error ≤ 1e-12; `P ≥ 1 − p_ns` gives `r_d = Δt′_rem` and `f_free = 1` exactly; the branch uses no second draw; `r_d ≤ Δt′_rem` (r̃ ≤ r̃_max) for every P in [0,1), including P = 0 and P just below `1 − p_ns`; `r̃ = r_d √(3κ_s′/(4Δt′_rem))` round-trips to 1e-14. Appended selftest rows in a new per-domain file. Programmatic.
  - notes: DONE. The law lives in the new header `src/mcnux_diffusion.hxx` (not `mcnux_trp.hxx`, which is constexpr-only): `diffusion_p_ns`, `diffusion_scatter_mass` (1 − p_ns via `expm1`, the one threshold definition), `diffusion_rtilde_max`, `diffusion_F` (alternating series below x = 0.5 to avoid cancellation, closed form above), `diffusion_G` (= 1 − F via `erfc`), `diffusion_invert` (fixed-cap bisection, 64 steps; F-space for target ≤ 1/2, G-space otherwise with a cancellation-free complement target), and the sampler `diffusion_displacement(P, kappa_s_p, dt_rem_p)` returning `DiffusionDisplacement {r_d, r_tilde, f_free, atom}`. Branch is "continuous only if P < q", so a = 0 and a NaN P land on the atom; the atom returns the input Δt′_rem bitwise and the literal `f_free = 1.0`. "No second draw" is a compile-time signature static_assert (one P argument, no RNG include). Rows 204..215 in the new `src/mcnux_selftest_diffusion.cxx` (all boolean/exact, so the golden is libm-independent), SIZE now 216; row 215 runs the sampler inside `amrex::ParallelFor` so the GPU compile-only CI jobs instantiate `erf`/`erfc`/`expm1` in device code. Verified: build; `unit-selftest` recaptured with header and rows 0..203 byte-identical, 12 lines appended; `test.sh` 31/31 with no other golden changed; gate 33 run / 0 skipped. A throwaway quad-precision check over 40000 (a, P) points (not in the repo) measured a worst r̃ error of 1.1e-15 against the 1e-12 bound. Not covered: device execution of `std::erf`/`erfc`/`expm1` (first uses in the thorn; sandbox is CPU-only, CI only compiles them); preconditions (P in [0,1), κ_s′ ≥ 0, Δt′_rem ≥ 0 and finite) are documented, not enforced; no `mpmath` in the sandbox, so no pinned high-precision triples in the battery. For T08: a continuous draw just below 1 − p_ns can return `f_free == 1.0` through the clamp — branch on the `atom` flag, never on `f_free == 1`; nothing calls these functions yet.

- [x] T05 — Correlated-momentum law, pure math (TRP-10)
  - spec: specs/trapped-regime-treatment.md (TRP-10, :279-321)
  - tests: `B(0.05 i)` equals the 21 tabulated values (1000, 18.74, 7.52, 4.75, 3.51, 2.78, 2.32, 2.00, 1.77, 1.60, 1.47, 1.36, 1.28, 1.21, 1.15, 1.10, 1.07, 1.04, 1.019, 1.0027, 1.0000001) exactly; values between nodes equal the linear interpolant to 1e-14; cos θ₂ equals the restated law at pinned (f_free, r) points to 1e-14 and lies in [−1, 1]; at `f_free = 1` cos θ₂ = 1 exactly and the outgoing direction equals `n̂_f` exactly for every r, including r = 0; the outgoing direction is a unit vector with `n̂_out·n̂_f = cos θ₂` to 1e-14. Appended selftest rows. Programmatic.
  - notes: DONE. In `src/mcnux_diffusion.hxx`, after the TRP-08 sampler: `diffusion_B(f_free)` (constexpr, function-local 21-value table, NaN-safe clamp to [0,1], two-weight interpolant `(1−t)B_i + tB_{i+1}` so nodes are bitwise — form node inputs as `i/20.0`, never `0.05*i`), `diffusion_cos_theta2(B, r)` (the spec's power form, clamped to [−1,1]), and `diffusion_momentum_direction(n_f, f_free, atom, r, u_phi)` returning `DiffusionMomentum {n_out, cos_theta2}`. The atom pin is keyed on the `atom` flag (spec :306-308 ties it to the TRP-08 atom): it returns `n_f` bitwise and the literal 1.0 without reading f_free, r or u_phi — consuming the two inert draws is the caller's job (T06/T08). A non-atom `f_free == 1` (reachable through the T04 clamp) samples B_20 = 1.0000001 as the paper does, so r = 0 gives cos θ₂ = −1 there (row 225 pins this). Azimuth basis about `n̂_f` is the branchless Duff et al. 2017 orthonormal basis (σ = sign of n_z by comparison; e1 = +x, e2 = +y at +z; finite at −z), φ₂ = 2π·u_phi; it is a free choice documented in the header banner and will be frozen by T09's goldens. Rows 216..226 via the new appender `append_diffusion_momentum_rows` in `src/mcnux_selftest_diffusion.cxx` (all boolean), SIZE now 227; the 21 nodes are also exact static_asserts. Verified: build; `unit-selftest` recaptured with header and rows 0..215 byte-identical, 11 lines appended; `test.sh` 31/31 with no other golden changed; gate 33 run / 0 skipped. Large-B cancellation: the power form at B_0 = 1000 carries ~B·eps absolute error, so the 1e-14 pinned points use f_free ≥ 0.05 plus pow-free closed forms and the f_free = 0 corner is bounded by 1e-14·(1+B); isotropy at f_free = 0 is not asserted (B_0 = 1000 is a finite stand-in). Not covered: device execution (sandbox is CPU-only; row 226 ran on the host execution space, GPU CI only compiles the local constexpr table and `pow/sqrt/sin/cos`). Nothing calls these functions yet.

- [x] T06 — Five-draw diffusion uniform wrapper (TRP-07)
  - spec: specs/trapped-regime-treatment.md (TRP-07, :323-339)
  - tests: the wrapper increments the event counter e by exactly 1 and returns `u(S, q, e, k)` for k = 0..4 in the order P, cos θ_f, φ_f, r, φ₂, bitwise equal to direct evaluations; it consumes the same five draws regardless of branch and no others; the two existing discrete wrappers are unchanged. Compile-time draw-map check plus an appended selftest row. Programmatic.
  - notes: DONE. `diffusion_uniforms(std::uint64_t S, std::uint64_t q, int &event_counter)` in `src/mcnux_interactions.hxx`, directly after `scatter_uniforms`: plain `constexpr noexcept`, pre-increments the counter exactly once (the `int &` binds to the particle's `IntIdx::event_counter`) and returns the POD `DiffusionUniforms {P, u1, u2, r, u_phi, e}` — the five raw uniforms `u(S,q,e,k)`, k = 0..4 through the new constants `draw_k_diffusion_{P,cos_theta,phi,r,phi2}`, plus the post-increment `e` as the log key. Unlike `episode_uniforms`/`scatter_uniforms` (untouched, caller-owned increment) the wrapper owns the increment. Fields are raw: `u1,u2` feed `fluid_frame_direction`, `P` feeds `diffusion_displacement`, `r,u_phi` feed `diffusion_momentum_direction`; no pre-transform. "Same five draws regardless of branch" is a signature pin (no branch/atom/f_free argument) as a static_assert, beside the new compile-time checker `detail::diffusion_draw_map_holds()` (step by exactly 1, literal k per field, second call lands on e0+2). Row 227 `diffusion.rng.draw_map` via the new appender `append_diffusion_uniforms_rows` in `src/mcnux_selftest_diffusion.cxx` (ten (S, q, e0) cases incl. e0 = 0 and 2147483000, host and `ParallelFor` legs compared bitwise with direct `u()`), SIZE now 228. Verified: build; `unit-selftest` recaptured with header and rows 0..226 byte-identical, one line appended (checked by `diff`/`cmp`); `test.sh` 31/31 with no other golden changed; strict gate 33 run / 0 skipped. Not covered: no mutation test of row 227 (a swapped map is a compile error, so the row was only seen passing); device execution of the by-reference counter mutation (sandbox is CPU-only, CI compiles only); do not constant-evaluate near `INT_MAX`. For T09: the episode loop already pre-increments e at every episode start (`src/mcnux_advance.hxx:389-394`) — the diffusion episode must not take both increments. Nothing calls the wrapper yet.

- [ ] T07 — Event-log schema widening and episode-kinematics audit
  - spec: specs/neutrino-matter-interactions.md (INT-01, INT-02; Verification "Draw-map audit" :214-218); matrix VSD:413-414; specs/trapped-regime-treatment.md (TRP-07 audit slot)
  - tests: each discrete-episode row carries what is needed to recompute it; the audit recomputes Δt_s and Δt_a from the logged uniforms by the INT-01 law and confirms the logged outcome equals the INT-02 competition (min rule, tie → scatter, zero opacity), exact tier; every cell-exit row ends on a cell face within the documented exit inflation; every live packet's step ends with a step-end, absorb or escape row; all existing audits still pass (e sequence, nothing after absorb/escape, weight and species immutable, 1e-14 elastic residual); the schema already has room for the diffusion episode (fifth uniform, new kind) so T09 does not widen it again. Goldens: the event-log TSV is recaptured for `interactions-fixedseed`, `trp-alpha-limit-explicit` and `trp-relabel-fixedseed`; `trp-alpha-limit-relabeled` stays a byte copy of the explicit capture and both members pass; packet and ledger goldens of these tests are unchanged. Programmatic.
  - notes: gap — event rows log neither p^t nor κ (`src/mcnux_eventlog.hxx:61-81`); the log has four uniform slots and no diffusion row kind (`:27-29`, `:54-68`). One recapture serves both the INT audit and the TRP-07 slot; doing them separately forces two recaptures of four golden dirs.

- [ ] T08 — Diffusion-episode operator with fixture selftests (TRP-09, TRP-10), not yet called from the episode loop
  - spec: specs/trapped-regime-treatment.md (TRP-09 :249-277, TRP-10 :313-321; Verification "Scheme identities" :389-395)
  - tests: on an analytic-metric fixture, static and boosted fluid (as rows 82/85 do): the two legs' coordinate durations sum to Δt_rem exactly over a pinned sweep of f_free including 0, 1 and non-representable fractions; at `f_free = 1` the advection displacement is exactly zero and the result equals a plain geodesic push over Δt_rem; with r_d forced to 0 the position is `x + (u^i/u^t)Δt_rem` to 1e-14; the outgoing momentum keeps the fluid-frame energy ν and the null closure to 1e-14, with weight and species unchanged; the net exchange is one effective scattering (`N(p_out − p_in)`, ΔL = 0). Appended selftest rows. Programmatic.
  - notes: scope — advection leg `x^i += (u^i/u^t)(1 − f_free)Δt_rem`, free-streaming leg (geodesic push over `f_free·Δt_rem` along `n̂_f`, with cos θ_f = 2u₁ − 1, φ_f = 2πu₂), outgoing momentum; inputs are the scattering cell's coefficients, u^μ and tetrad. Reusable pieces: `fluid_frame_direction` (`src/mcnux_tetrad.hxx:266-272`), `fluid_momentum_to_coordinate` (`:281-294`), `transform_to_coordinate_frame` (`:321-325`), `scattering_delta` (`src/mcnux_srcterms.hxx:81-89`), checked geodesic stepping (`src/mcnux_advance.hxx:409-424`). Depends on T04, T05. Split from T09 because the `f_free → 0` limit cannot be reached by sampling in a fixed-seed run.

- [ ] T09 — Diffusion entry in the episode loop + `trp-diffusion-fixedseed` benchmark (TRP-06, TRP-07)
  - spec: specs/trapped-regime-treatment.md (TRP-06 :182-217, TRP-07, Verification :389-395, :403-406); benchmark row VSD:264; matrix VSD:424-428
  - tests: (1) criterion is `κ_s′Δt′_rem > τ_diff` with `Δt′_rem = Δt_rem/u^t` and the **active** scattering opacity (relabeled when selected) at the packet's ν in the scattering cell; (2) event log: at most one diffusion episode per (packet, step); none without a prior performed scattering in that step; no post-scatter sampling episode begins once the criterion holds; no absorption or removal during the diffusion remainder; (3) draw-map audit: each diffusion episode advances e by 1 and consumes exactly five draws k = 0..4 in the pinned order, in both branches; prelude episodes are audited per INT-06; (4) causal cap `r_d ≤ Δt′_rem` in every logged episode; the two legs sum to Δt_rem exactly and every surviving packet ends on the step boundary; every atom-branch episode has outgoing direction `n̂_f`, cos θ₂ = 1 exactly and zero advection; the pinned population contains at least one atom-branch and one continuous-branch episode; (5) ledger closure to 1e-13 in every step, the diffusion exchange tallied as one effective scattering; (6) a diffusion displacement that leaves the domain is an escape; the excursion check still precedes every access; (7) regression: all 31 existing harness goldens unchanged; `trp-alpha-limit` pair still byte-identical; all script gates keep their outcome. Programmatic.
  - notes: scope — runtime parameter `tau_diff` (default 3); the criterion after every performed scattering; exactly one diffusion episode finishing the step; event-log diffusion row and its audit; new harness test with golden packet, ledger and event-log TSVs. The coefficient step is `episode_coefficients()` in `src/mcnux_advance.hxx` since T03 (line numbers below pre-date it, shifted by about +60). Single insertion site: the scatter branch of the episode functor (`src/mcnux_advance.hxx:490-548`), shared by the driver and the creation-step remainder; escape tally at `:585-591`. `interaction_time` uses `p^t/ν` (`src/mcnux_interactions.hxx:122-128`); that agrees with the spec's `1/u^t` form only for a comoving/static fluid, so implement the spec form deliberately. Risks: `agent_scripts/gates/episode_cap_driver_abort.par:39,63` uses `kappa_s0[0] = 100` — with the default threshold its packets enter diffusion and likely never reach the episode cap, so the `episode_cap_{driver,remainder}` pairs need a large `tau_diff` override (remainder pair not inspected). `stats-scatterbox` (mean depth ~1.99, `MCNuX/test/stats-scatterbox.par:52-55`) and `trp-relabel-fixedseed` (~1.29, `trp-relabel-fixedseed.par:30`) sit below 3; other tests and the table-mode gates were not checked against the criterion. `diffusion_uniforms()` (T06) owns the e increment while the episode loop pre-increments e at every episode start (`src/mcnux_advance.hxx:389-394`) — the diffusion episode must take exactly one of them. Depends on T03, T06, T07, T08; blocks T10, T11.

- [ ] T10 — `stats-diffusion` benchmark
  - spec: specs/trapped-regime-treatment.md (Verification "Diffusion sampling law" :382-388); specs/verification-suite-design.md (VER-07, VSD:307-309); matrix VSD:426, :428
  - tests: one run yields z-score rows (estimate, expected, σ, z) for (1) the no-scatter atom frequency against `exp(−κ_s′Δt′_rem)`; (2) the continuous branch's r̃ first and second moments against the analytic moments of `f(r̃)/F(r̃_max)` on `[0, r̃_max)`; (3) the sampled cos θ₂ distribution, conditioned on f_free bins, against the θ₂ law with interpolated B. Every |z| ≤ 4 at N_p = 1048576 and seed 1296518744 (or pins documented in the parfile); σ method documented and its formulas covered by static_asserts/selftest rows; golden z rows at 1e-12. Statistical, programmatic.
  - notes: depends on T09. Reuse `zscore()` (`src/mcnux_stats.hxx:58-95`), `StatsDiagView` (`src/mcnux_stats_writer.hxx:35-61`), the per-benchmark sigma-header pattern (`mcnux_stats_{emission,beam,scatterbox}.hxx`), and the param/schedule precedent (`MCNuX/param.ccl:401-492`, SCH:326-378, :698-716).

- [ ] T11 — `trp-overlap-consistency` benchmark
  - spec: specs/trapped-regime-treatment.md (Verification "Overlap consistency" :396-402); VSD:310-313; matrix VSD:424
  - tests: in a moderate-depth cell (`κ_s′Δt′_rem` near τ_diff), two populations that share the identical discrete prelude through the first performed scattering — one with the threshold just above, one just below — give end-of-step position and direction distributions that agree within 4σ; z rows archived as golden data. Statistical, programmatic.
  - notes: depends on T09, same plumbing as T10. How one harness run hosts both populations is decision D6.

## Tier C — Equilibration benchmarks (arbiters for five specs)

- [ ] T12 — `stats-equilibration-explicit` benchmark
  - spec: specs/verification-suite-design.md (VER-07 VSD:304-306, VER-05 :222-224); specs/opacity-eos-evaluation.md (:305-309); matrix rows CNV-05, OPA-04, TRP-01, VER-04, VER-05
  - tests: uniform equilibration box, analytic mode, explicit scheme, `η_scale = 1`: z rows for the packet spectrum per energy bin and for the energy density against `J_eq(E) = 4πE³/(hc)³ · f_eq(E)` (equivalently η/(κ_a c)), per species including νx; every |z| ≤ 4 at the pinned count and seed; golden z rows at 1e-12. Statistical, programmatic.
  - notes: gap — no parfile, no radiation spectrum or energy-density estimator among the `mcnux_stats_*` files. BLOCKED on decision D2 (packets escape a non-periodic box; the no-new-feature option is an optically thick box with an interior-only estimator). Flagged missing by five slices — one task, not five. A natural host for the equilibration-box half of T15.

- [ ] T13 — `stats-equilibration-relabeled` benchmark
  - spec: specs/trapped-regime-treatment.md (Verification "Equilibration box" :377-381, "Control enforcement" :370-372); VSD:304-307; matrix VSD:422
  - tests: the T12 box with relabeling and the selection rule active at α < 1: spectrum and energy density within 4σ of the same `J_eq`; a measured event-count reduction relative to the explicit leg archived as a golden row; the per-cell diagnostic (`mcnux_trp_alpha_diag`) shows `κ_a′Δt_c ≤ ξ` in every step with bitwise α reproduction and zero violations. Statistical, programmatic.
  - notes: depends on T12 (estimator) and on T09 or an explicit `tau_diff` pin, because relabeling creates effective scattering that can meet the diffusion criterion. The harness cannot compare two tests, so how the explicit event count reaches this run is a design choice.

## Tier D — Background closed-form leg (VER-03, VER-04)

- [ ] T14 — Schwarzschild closed-form leg in `schwarzschild-id`
  - spec: specs/verification-suite-design.md (Verification "Background closed forms" VSD:355-367; VER-03 :160-180)
  - tests: a parameter-gated MCNuX-side check reads the ADMBaseX variables at pinned grid points and compares them with the formulas restated independently in MCNuX (MCNuX never links `TestMCNuX`): `γ_ij = ψ⁴δ_ij` component-wise with `ψ = 1 + M/(2r)`, `α = (1 − M/(2r))/(1 + M/(2r))`, `K_ij = 0`, `β^i = 0`, and the identity `α(1 + M/(2r)) = 1 − M/(2r)`; all to 1e-14 relative at every sampled point; result rows archived as golden data and the harness identical-file count for the test rises (2 per golden file); default off, so every other golden is unchanged. Programmatic.
  - notes: gap — no check parameter, routine or result table; goldens hold base-thorn field TSVs only; `MCNuX/test/schwarzschild-id.par:14-16` records a one-time spot check.

- [ ] T15 — Hydro-profile closed-form leg in `hydro-sphere-id` and one equilibration-box benchmark
  - spec: specs/verification-suite-design.md (VSD:355-367; VER-04 :182-200)
  - tests: the same gated check reports, at pinned points on both sides of the sphere surface, `(ρ, T, Yₑ) = (ρ₀, T₀, Yₑ₀)` for cell centres with `|x − x₀| ≤ R_s` and the ambient values otherwise, zero velocity, and zero for the other variables the writer sets; to 1e-14; the equilibration-box profile (`(ρ₀, T₀, Yₑ₀)` everywhere) is checked the same way in one benchmark that activates it (which one is free); result rows golden. Programmatic.
  - notes: depends on T14 (mechanism).

## Tier E — `ownership-multibox` (GPU-05, GPU-06, CTX-03)

- [ ] T16 — `ownership-multibox` benchmark with after-step placement check
  - spec: specs/particle-container-and-gpu.md (GPU-05; Verification "Ownership invariant" :416-419); VSD:245; matrix VSD:448
  - tests: Minkowski, ≥ 2 boxes on one rank, packets crossing box faces during the step; a parameter-gated check after every step confirms each packet's position lies in the box/tile that stores it, on the finest level covering it; packets checked and violations (zero) archived as golden rows per step. Programmatic.
  - notes: gap — no parfile; no placement check anywhere in `src/`. Two-box bases: `MCNuX/test/ghost-fold-driver-twobox.par:87`, `agent_scripts/gates/excursion_bound_push_ok.par:63`. The spec says "multi-tile" but packet tiles are untiled by default (`do_tiling = false`) — decision D7. Spec line numbers are the synthesis's pre-repair values; the file gained a recovery clause at :236-292, so later citations shift (search by heading).

- [ ] T17 — Recorded bounded-motion audit in `ownership-multibox`
  - spec: specs/particle-container-and-gpu.md (GPU-05 excursion clause :252-302; Verification "Bounded-motion audit" :420-430); matrix VSD:448-449
  - tests: `ownership-multibox` archives, per step, the derived bound `G_d = g_d − m_d` and the measured maximum excursion `e_d`, with measured ≤ derived in every step and a nonzero maximum in at least one step; the measured value is the guard's own measurement, taken once and shared by the abort and the audit; conforming runs are unaffected bitwise — every existing golden and the `excursion_bound_{push,driver,remainder}` gates keep their outcome. Programmatic.
  - notes: gap — the guard records violation counts only, not the per-step maximum (`src/mcnux_excursion.hxx:154-162`). Depends on T16. Spec line numbers pre-date the recovery-clause insertion (see T16).

- [ ] T18 — Scheduling-mode invocation counters (CTX-03)
  - spec: specs/carpetx-thorn-integration.md (Verification "Scheduling-mode check" :238-242); VSD:245; matrix VSD:457
  - tests: a per-invocation counter in every container-walking routine active in `ownership-multibox` (walkers listed at SCH:98-104, :147-193, :226-247, :276-309, :337-343, :371-377, :394-398, :560-573, :627-641, :668-681, :709-715, :763-779) shows exactly one invocation per traversal of its schedule bin — one per `CCTK_EVOL` iteration for in-step routines — independent of the number of boxes, never per box or tile; archived as golden rows. Programmatic.
  - notes: depends on T16.

- [ ] T19 — Regrid leg (GPU-06)
  - spec: specs/particle-container-and-gpu.md (GPU-06 :304-316); matrix VSD:449
  - tests: a run in which the grid hierarchy changes after packets exist; packets are redistributed onto the new hierarchy before the next transport operation touches them; the T16 placement check passes in every step, including the first after the regrid; golden rows. Programmatic.
  - notes: gap — the lazy re-layout on a `GetEpoch` change (`src/mcnux_geodesic.cxx:109-133`) has no test; `multilevel_freestream_ok` runs two levels but asserts no placement (`GP:515`). Depends on T16. Only the synthetic-packet free-streaming fixture may run with `max_num_levels > 1` (interim rule). Two-level parfile requirements are in CLAUDE.md Testing. A second parfile needs a VER row (D12). Spec line numbers pre-date the recovery-clause insertion (see T16).

## Tier F — `cadence-lag` and recovery (CTX-05, HYD-01, HYD-03, HYD-04, GPU-04)

- [ ] T20 — `cadence-lag`: once-per-step counter and source checksum
  - spec: specs/carpetx-thorn-integration.md (CTX-05; Verification "Cadence observables" :225-232); VSD:246; matrix VSD:459
  - tests: uniform sphere, analytic mode, ODESolvers evolving a trivial state with a multi-stage method: golden per-iteration `transport_step_count` increments exactly once per `CCTK_EVOL` iteration (four RHS evaluations per step, one transport advance) and golden per-iteration checksums/norms of `rad_force` and `lepton_source`, at 1e-12. Programmatic.
  - notes: gap — the counter exists (`MCNuX/interface.ccl:40-43`, `src/mcnux_cadence.cxx:62-77`) but no parfile outputs it; no source-term checksum diagnostic exists; no test evolves any ODESolvers state. `TestMCNuX` is initial-data only (VER-02), so the trivial evolved state needs a provider — decision D8.

- [ ] T21 — Fluid step-change injection and one-step lag
  - spec: specs/hydro-coupling-source-terms.md (Verification "One-step lag" :270-274; HYD-03, HYD-04); specs/carpetx-thorn-integration.md (:229-232); matrix VSD:439-440
  - tests: a step-function change injected into the fluid state at iteration n leaves the source terms read at iteration n unchanged and first changes those read at iteration n+1; sources are zero before the first transport step; archived as golden TSV at 1e-12. Programmatic.
  - notes: depends on T20. The injector has no home yet (no `evol`/`PostStep` scheduling in `TestMCNuX`) — decision D8.

- [ ] T22a — Interim recovery refusal: abort a recovered run with transport active, with the `recovery_transport_{abort,ok}` gate
  - spec: specs/particle-container-and-gpu.md ([MCNX-GPU-04] checkpoint/recovery clause :236-292; gate :511-524; detection freedom :578-581; restart assumption :628-643)
  - tests: a run that actually recovers from a checkpoint with transport active (emission, interactions, or the synthetic-packet fixture) aborts with an MCNuX error naming recovery before any evolution; fresh starts, transport-inactive recoveries and checkpoint writing are not refused; the `recovery_transport_{abort,ok}` gate pair passes by the exact criterion in the spec's gate clause; all existing harness goldens and gates unchanged. Programmatic.
  - notes: the clause was authored in this plan run to close a confirmed spec gap (code checkpoints the source terms and `transport_step_count` but not the packets, the id counter or the escape/clamp accumulators — `src/mcnux_escape.hxx:64-70`, `src/mcnux_clamp.hxx:22-23` — so a recovered run silently continued with an empty population). The refusal is an interim default pending an owner decision (D1); the clause also records what persistence must guarantee if chosen instead. The gate needs a two-run (write checkpoint, then recover) helper in `GP`, shared with T22. `validate_specs.sh` has not been run on the edited spec.

- [ ] T22 — Checkpoint/recovery leg for the source terms
  - spec: specs/hydro-coupling-source-terms.md (HYD-01 :127-134; Verification :268-269); VSD:246; matrix VSD:437
  - tests: a checkpoint taken between transport and the partner's read point, followed by recovery, reproduces the partner-visible `rad_force` and `lepton_source` (the T20 checksums at the read point equal the uninterrupted run's, 1e-12). Programmatic.
  - notes: depends on T20 and T22a. Under the interim rule of [MCNX-GPU-04] the recovery leg runs transport-inactive after recovery. The source terms and the counter are checkpointed (`MCNuX/interface.ccl:309-319`, `:40-43`). The harness cannot express a two-run comparison in one parfile — decision D8 (script gate vs harness parfile).

## Tier G — Optional Tmunu contract (HYD-06)

- [ ] T23 — Tmunu estimator core and closed-form rows
  - spec: specs/hydro-coupling-source-terms.md (HYD-06 :205-237; Verification "Tmunu closed forms" :278-284); matrix VSD:442
  - tests: one packet in one cell on Minkowski gives `q_{μν} = N p_μ p_ν/(√γ α p^t ΔV)` to 1e-14; a uniform q field gives `eT(v) = q` exactly at every interior vertex; a q field linear in the coordinates is reproduced exactly at vertices; the vertex-total identity `Σ_v = Σ_c q(c)` holds to machine tier on a periodic/interior region. static_asserts plus appended selftest rows. Programmatic.
  - notes: scope — pure header for `q_{μν}(c) = (1/ΔV) Σ N p_μ p_ν/(√γ α p^t)` with `p_t = −α²p^t + β^i p_i`, and the 8-point cell-to-vertex average `eT(v) += Σ_d q(v − d)/8`; no grid or TmunuBaseX dependence. This alone satisfies the matrix row; `unit-selftest`'s row in VSD:240 already lists "Tmunu closed forms".

- [ ] T24 — Tmunu contributor routine
  - spec: specs/hydro-coupling-source-terms.md (HYD-06, HYD-07)
  - tests: a default-off parameter; when off, every existing golden is unchanged and MCNuX writes no foreign variable; when on, a routine in `TmunuBaseX_AddToTmunu` accumulates (`+=` only, READS + WRITES) into `eTtt/eTti/eTij` from the end-of-step population, and a golden benchmark's vertex values equal the 8-point average of the cell `q`; the run passes with poison on and `presync_mode = "mixed-error"`. Programmatic.
  - notes: depends on T23; BLOCKED on decision D5. `INHERITS: TmunuBaseX` would force every MCNuX test parfile (31) and gate parfile to activate it (already in the pinned ThornList, `agent_scripts/sandbox/mcnux.th:28`). Needs a VER row (D12). T34's output-surface audit must admit the TmunuBaseX variables once this lands.

## Tier H — Matrix-named selftest rows

- [ ] T25 — RNG device-kernel leg (RNG-01/02/04/06)
  - spec: specs/rng-and-statistical-acceptance.md (Verification :115-117); matrix VSD:394
  - tests: appended rows evaluate, inside an `amrex::ParallelFor` kernel, the three KAT vectors (all four words bit-exact), the four `[0,1)` closed forms (`u64 = 0, 2^11 − 1, 2^11, 2^64 − 1`), and a purity batch of `u(S, q, e, k)` tuples (repeated and in permuted order), each bitwise equal to the host evaluation; passes on the CPU build and compiles in the CUDA and ROCm CI jobs. Programmatic.
  - notes: gap — rows 0..8 are host calls; deferred note at `src/mcnux_rng.hxx:35-40`. Precedent `src/mcnux_selftest_table_residency.cxx:125`. Real device execution cannot be shown here (D10).

- [ ] T26 — η_e unit-boundary row (OPA-02)
  - spec: specs/opacity-eos-evaluation.md (Verification "Unit-boundary checks" :298-299)
  - tests: at pinned (μ_e, T) points, `μ_e[MeV]/T[MeV]` and `μ_e/(k_B T[K])` with `T[K] = T[MeV] × 1.160451812e10` agree to machine tier. Appended row. Programmatic.

- [ ] T27 — DPY/DSY inversion-wrapper parity rows (OPA-01, CNV-05)
  - spec: specs/opacity-eos-evaluation.md (Verification "Kernel-parity" :294-297; OPA-07); specs/conventions-and-units.md (CNV-05)
  - tests: for each of the four wrappers, the MCNuX value equals the directly invoked WeakLibInterp kernel output bitwise at pinned in-range points, with the Kelvin conversion applied to the result and, for the Guess variants, to the guess; `Error ≠ 0 ⇒ T = 0` is surfaced for these variants. Appended rows. Programmatic.
  - notes: gap — only the DEY variants have parity rows (`src/mcnux_selftest_opacity.cxx:77-101`); `eos_invert_{dpy,dsy}_{noguess,guess}` (`src/mcnux_opacity.hxx:179-219`) are untested.

## Tier I — Meta-tests and non-harness gates named by the matrix

- [ ] T28 — Contributor-split meta-test (HYD-03)
  - spec: specs/hydro-coupling-source-terms.md (Verification "Zero-then-add protocol" :263-268); matrix VSD:439
  - tests: with the synthetic deposit split into two contributors (each a READS + WRITES `+=` pair after the zero point), `rad_force`, `lepton_source` and the ledger equal the single-contributor `source-zero-add` numbers at harness tolerance (golden = copy of the single-contributor capture, the `trp-alpha-limit` pattern); the run completes with poison on and no driver validity error. Programmatic.
  - notes: a new harness parfile needs a VER row (D12); a script-gate comparison avoids that.

- [ ] T29 — Under-declared-routine meta-test (CTX-04)
  - spec: specs/carpetx-thorn-integration.md (Verification "Validity-machinery run" :233-237); matrix VSD:458
  - tests: a parameter-gated fixture routine that omits a `WRITES:` declaration makes the run abort with the driver's checksum/poison error; the valid twin, differing in exactly one parameter line, completes. Table-free, so it runs in CI. Programmatic.
  - notes: the error comes from CarpetX, and `check_runtime_abort` requires "in thorn MCNuX" (`GP:153`), so the helper needs a variant. Use a write omission: an undeclared read may go undetected.

- [ ] T30 — Configure-time negative gate (CTX-02, BLD-02)
  - spec: specs/build-and-integration.md (Verification "Configure-time gates" :194-197); specs/carpetx-thorn-integration.md (:219-221); matrix VSD:456, :471
  - tests: a ThornList without `CarpetX/CarpetX` fails at configure on MCNuX's `REQUIRES CarpetX`; one without `WeakLibInterp/WeakLibInterp` fails on `REQUIRES WeakLibInterp`; the pinned list still configures; the gate never overwrites the `mcnux` configuration. Programmatic.
  - notes: `agent_scripts/build.sh:28` hardcodes the configuration name (`MCNXTHORNLIST` at `:18` is only a partial hook); T30 and T31 share the need for an alternate configuration name — whichever lands first adds it. Required-vs-optional is decision D9.

- [ ] T31 — Smoke build and start without `TestMCNuX` (BLD-06)
  - spec: specs/build-and-integration.md (Verification "Activation-split audit" :208-213); matrix VSD:475
  - tests: a configuration whose ThornList omits `MCNuX/TestMCNuX` configures, builds, and starts MCNuX with a parfile that does not activate `TestMCNuX`, exiting 0. Programmatic.
  - notes: shares the alternate-configuration mechanism with T30. Costs a second full build. Required-vs-optional is decision D9.

- [ ] T32 — Run-twice bitwise gate for analytic fixed-seed runs (RNG-06)
  - spec: specs/rng-and-statistical-acceptance.md (RNG-06; Verification :119); matrix VSD:399; also specs/packet-representation-and-sampling.md (:208-212), specs/neutrino-matter-interactions.md (:219-223), specs/particle-container-and-gpu.md (:456-462)
  - tests: `interactions-fixedseed` run twice yields byte-identical event-log and packet TSVs; `emission-fixedseed` run twice yields byte-identical packet sets (ids, states). Table-free, so it runs in CI. Programmatic.
  - notes: gap — run-twice identity was a manual step at capture (`MCNuX/test/emission-fixedseed.par:44-53`, `interactions-fixedseed.par:63`); `check_repeatable` is used only by table-mode cases (`GP:619`, `:650`, `:666`). Reuse `check_repeatable` (`GP:399-404`).

- [ ] T33 — Repository and parfile static audit (BLD-01/04/05/06)
  - spec: specs/build-and-integration.md (Verification "Layout audit" :214-217, "Activation-split audit" :208-211; ThornList block :126-143); matrix VSD:470, :473-475
  - tests: a no-build script passes on the tree and fails on each planted violation: exactly two thorns carry ccl files; no `specs/fixtures`; no `TestMCNuX/test`; tracked files under `specs/` are the 13 corpus files plus `tools/validate_specs.sh` (tracked only — `specs/.ralph/logs` is ignored); `agent_scripts/sandbox/mcnux.th` matches the spec block member for member; `TestMCNuX` appears in an ActiveThorns setting (not a comment) only in `MCNuX/test/*.par` and `agent_scripts/gates/*.par`. Wired into CI. Programmatic.
  - notes: required-vs-optional is decision D9.

- [ ] T34 — Forbidden-construct and output-surface sweep (RNG-05, GPU-07, CTX-07, CTX-01, HYD-07)
  - spec: specs/rng-and-statistical-acceptance.md (RNG-05); specs/particle-container-and-gpu.md (GPU-07 :318-325); specs/carpetx-thorn-integration.md (CTX-01, CTX-07); specs/hydro-coupling-source-terms.md (HYD-07 :239-244); matrix VSD:398, :443, :450, :455, :461
  - tests: a no-build script passes on the tree and fails on each planted violation: no AMReX stateful RNG (`AMReX_Random`, `RandomEngine`, `ParallelForRNG`) in thorn sources; no `ParConstIter`, per-particle OpenMP loops or AoS particle container; the only driver header included is `<carpetx.hxx>`; every `WRITES:` in `MCNuX/schedule.ccl` and every `CarpetX::write` target is an `MCNuX::` variable; comments are ignored. Programmatic.
  - notes: currently all satisfied by inspection. T24 adds the TmunuBaseX exception. Required-vs-optional is decision D9.

- [ ] T35 — Constants and unit-parameter sweep (CNV-02, CNV-03)
  - spec: specs/conventions-and-units.md (:122, :132); matrix VSD:389-390
  - tests: a no-build script passes on the tree and fails on planted violations: no unit-selecting runtime parameter in either thorn's `param.ccl`; pinned physical constants and conversion factors appear as literals only in `src/mcnux_units.hxx`, with a documented allowlist for `detail::pi` (`src/mcnux_tetrad.hxx:62`), the 8.75e-6 cm⁻¹ estimate (`src/mcnux_table_residency.cxx:392`), synthetic-table axis values and numbers in parfile comments. Programmatic.
  - notes: required-vs-optional is decision D9.

- [ ] T36 — Schwarzschild drift and order acceptance gate (GEO-04, GEO-05)
  - spec: specs/geodesic-propagation.md (Verification "Convergence study" :155-157); VSD:242; matrix VSD:411-412
  - tests: from the three legs' `mcnux_packet_diag` output: `|p_t(T) − p_t(0)|/|p_t(0)| ≤ 1e-5` for every trajectory at the base leg Δt = M/4; observed convergence order ≥ 2 for the `p_t` drift across M/4, M/8, M/16; observed order ≥ 2 for the position error. Script gate (the harness cannot compare across tests). Programmatic.
  - notes: gap — the harness only diffs the three goldens at 1e-12; the figures live in a parfile comment (`MCNuX/test/schwarzschild-pt.par:36-50`); the position-error order is recorded nowhere. A researcher's static spot check gives base-leg drift 8.9e-12 for packet 0 and position self-difference ratios ~16–17 (order ~4), so the gate should pass as is. Whether an executable check is required is decision D9.

- [ ] T37 — Table-mode vs analytic-mode identical-golden pair (VER-05)
  - spec: specs/verification-suite-design.md (Verification "Analytic-mode identities" VSD:368-372)
  - tests: a table-mode run and an analytic-mode run pinned to identical coefficient values on a matched state are diffed against the same golden numbers (the α = 1 pattern), so the mode switch changes no downstream path. Programmatic.
  - notes: gap — rows 76..78 test the pure dispatch with a synthetic callable only (`src/mcnux_selftest_coefficients.cxx:112-152`). How identical coefficients are pinned is unspecified and production tables are absent in CI; the in-code synthetic tables (`src/mcnux_synth_tables.hxx:40-81`) could serve — decision D11. Needs a VER row (D12).

## Tier J — Hardening (lower priority)

- [ ] T38 — u^μ normalization check at consumption (PKT)
  - spec: specs/packet-representation-and-sampling.md (:191-193: `g_μν u^μ u^ν = −1`, "checked to machine tier at consumption")
  - tests: appended selftest rows show the lifted u^μ satisfies the normalization to machine tier for static and boosted states on flat and non-flat metrics; a superluminal or non-finite velocity is detected (runtime row, not static_assert) rather than propagated; conforming runs are unchanged bitwise (all goldens). Programmatic.
  - notes: gap — the lift computes `W = 1/√(1 − v²)` with no guard (`src/mcnux_fluid.hxx:146-160`) and emission feeds it straight to the tetrad (`src/mcnux_emission.cxx:535-536`). A run-level abort gate needs a velocity option in `TestMCNuX`, shared with T48.

- [ ] T39 — Selftest for the face-aware geodesic step (GEO)
  - spec: specs/geodesic-propagation.md (Implementation freedom, constraint (b), :205-207)
  - tests: on synthetic vertex data, a step that crosses no face is bitwise equal to the plain `geodesic_step`; a crossing sub-step ends on the face; constant fields stay exact across faces. Appended rows. Programmatic.
  - notes: gap — no selftest calls `geodesic_step_cellwise`, `at_anchor` or `AnchoredVertexGather`; constraint (b) is argued only in comments (`src/mcnux_geodesic.hxx:456-463`). Hardening not mandated by a spec line.

- [ ] T40 — Declare the under-specified schedule orderings
  - spec: specs/carpetx-thorn-integration.md (CTX-04/05 schedule contract)
  - tests: the three routines have a declared order relative to `MCNuX_EpisodeDriver` and `MCNuX_Emission`; all harness goldens and gates unchanged. Programmatic.
  - notes: gap — `MCNuX_FluidGatherDiag` (SCH:560) and `MCNuX_TableResidencyCheck` (SCH:585) are ordered only `AFTER MCNuX_GeodesicPush`, which is not scheduled when interactions are on (SCH:224, :238); `MCNuX_IdContractCheck` (SCH:394) has no ordering against `MCNuX_Emission` (SCH:627), which also removes packets. No shipped test combines the affected switches.

- [ ] T41 — Analytic-mode bitwise bin-centre and weight check in CI (PKT-03)
  - spec: specs/packet-representation-and-sampling.md (Verification "Bin-center exactness" :206-207)
  - tests: for an analytic-mode emission run, every created packet's fluid-frame ν equals its bin centre bitwise and every weight equals `E_p/ν` to machine tier; runs without tables. Programmatic.
  - notes: gap — the bitwise check exists only for table mode (`GP:323-384`), skipped without tables; `check_created_packets` assumes table-mode log lines and a sphere setup (`GP:342-362`).

- [ ] T42 — Validator: scope the closure check to the coverage matrix
  - spec: specs/README.md (:58); specs/verification-suite-design.md (VER-08)
  - tests: an id present only outside the matrix section fails closure; the current corpus still passes (sandbox only, `MCNX_FLESH_ROOT` set). Programmatic.
  - notes: gap — `specs/tools/validate_specs.sh:533` greps the whole VSD file, so an id mentioned only in prose or the benchmark table passes; the README "ok" line (`:581`, `:634`) prints only if no earlier check failed. The file lives under `specs/` — decision D12.

- [ ] T43 — Multi-rank ledger closure and a 2-rank smoke gate
  - spec: specs/hydro-coupling-source-terms.md (HYD-05); specs/README.md (:20 ownership, :18 conservation)
  - tests: either a 2-rank run closes the five-channel ledger to 1e-13 and passes the placement check, or a run with `test_ledger_closure` on more than one rank is refused at PARAMCHECK with a gate pair. Programmatic.
  - notes: BLOCKED on decision D4. Gap — the closure grid sum and the event audits are rank-local (`src/mcnux_srcterms.cxx:153-157`, `:170`; `src/mcnux_interactions.cxx:119-127`) while deposits cross ranks through the boundary sum (`src/mcnux_gather.hxx:236`), so an NPROCS > 1 closure would likely abort spuriously (inferred, not run); the id-contract check and diagnostic tables are rank-local too (`src/mcnux_interactions.cxx:334-336`); nothing refuses it.

- [ ] T44 — Guards for silently ignored test switches
  - spec: specs/carpetx-thorn-integration.md (no line mandates it; consistency with the existing PARAMCHECK conflicts at `src/mcnux_paramcheck.cxx:131-297`)
  - tests: each combination aborts at PARAMCHECK naming the parameter, with an abort/ok gate pair; existing goldens unchanged. Programmatic.
  - notes: gap — `test_emission` without `enable_emission` is silently ignored (SCH:652, `MCNuX/param.ccl:381-383`); `test_fluid_gather` without packets silently writes zeros (`param.ccl:104-105`).

- [ ] T45 — Ledger closure in the three existing stats benchmarks
  - spec: specs/hydro-coupling-source-terms.md (Verification "Ledger closure" :260-262)
  - tests: with closure on, the 1e-13 bound holds in every step at the pinned packet counts (unverified at about 10⁶ packets); archived z rows unchanged. Programmatic.
  - notes: gap — `stats-emission`, `stats-beam` and `stats-scatterbox` deposit but do not set `test_ledger_closure`. The spec says "every deterministic benchmark"; whether the stats set counts is unclear.

- [ ] T46 — Assert gathered-group centering through `CarpetX::indextype` (CTX-01)
  - spec: specs/carpetx-thorn-integration.md (:14-16, :122, :131-134; recorded assumption :297-300)
  - tests: a run aborts with a clear error if a gathered metric group is not vertex-centred or a fluid group not cell-centred; all goldens unchanged. Programmatic.
  - notes: gap — centering is assumed, never queried (`src/mcnux_gather.hxx:113-127`, `:138-152`; `src/mcnux_geodesic.cxx:86-87`).

- [ ] T47 — Literal-word packing fixture (RNG-03)
  - spec: specs/rng-and-statistical-acceptance.md (RNG-03 :71-83); matrix VSD:396 ("pinned tuples → pinned words")
  - tests: pinned (S, q, e, k) tuples map to pinned literal counter and key words (static_assert or appended row). Programmatic.
  - notes: gap — the existing check compares `philox_input` with `lo32/hi32` of its inputs (`src/mcnux_rng.hxx:483-486`), not with literal words.

- [ ] T48 — End-to-end benchmark on a curved metric and/or moving fluid
  - spec: specs/packet-representation-and-sampling.md (PKT-02 `√−g` in the count law, PKT-04); specs/neutrino-matter-interactions.md (INT-01/02) — not mandated by either
  - tests: golden packet and ledger rows for an emission + interaction run on Schwarzschild and/or with a nonzero fluid velocity; null and ν-recovery identities hold at every created packet; ledger closes to 1e-13. Programmatic.
  - notes: gap — all 15 interaction-enabled parfiles and all emission parfiles are flat and at rest; `sqrt_neg_g` (`src/mcnux_emission.cxx:352-356`) and the boosted tetrad have no end-to-end golden; `TestMCNuX` has no velocity parameter. Would expose the curved-metric questions in D13. Needs a VER row (D12) and a `TestMCNuX` profile parameter.

- [ ] T49 — Fix stale references and comments
  - spec: specs/README.md (documentation accuracy; no acceptance line)
  - tests: build passes; all harness goldens and gates unchanged. Programmatic.
  - notes: items — `MCNuX/param.ccl:494` cites the nonexistent `specs/rng-and-reproducibility.md`; `.github/workflows/ci.yml:163` step name lists two ids for a gate covering many; `src/mcnux_stats.hxx:17-22, 103-107` and `src/mcnux_selftest_stats.cxx:10-11, 56-59` gloss the seed as 0x4D434E58 where the spec reads 0x4D474E58; `src/mcnux_rng.hxx:37` ("T25d") and `src/mcnux_geodesic.hxx:25-27` ("T16") cite a plan that no longer exists (unrelated to this plan's T-numbers); "later task" comments at `src/mcnux_trp.hxx:48-50`, `src/mcnux_selftest_trp.cxx:11-12`, `src/mcnux_coefficients.hxx:23-25, 143-146`, `src/mcnux_opacity.hxx:40-43`; `src/mcnux_particles.hxx:36` cites `CarpetX/CarpetX/src/interp.hxx` where the spec path is `.../src/ops/interp.hxx`.

## Decisions & non-blocking spec items

Decisions that block or shape tasks:

- **D1 — Packet population across checkpoint/recovery.** Interim rule now in `specs/particle-container-and-gpu.md` ([MCNX-GPU-04] clause): refuse a recovered run with transport active (T22a). Owner still to choose between keeping the refusal and persisting the population, id counter and accumulators (the clause lists what persistence must guarantee). No matrix leg was added in VSD for the new gate.
- **D2 — How the equilibration box reaches equilibrium.** Transport aborts on periodic domains, so packets escape a uniform box. Options: an optically thick box with an interior-only estimator (no new feature), or the periodic wrap (D3). Blocks T12, T13.
- **D3 — Periodic wrap of packets.** The abort is an interim rule pending an owner decision (`specs/particle-container-and-gpu.md` GPU-05; `src/mcnux_paramcheck.cxx:18-24, 62-75`). Not planned as a task until decided.
- **D4 — Multi-level emission/deposit/closure and multi-rank verification.** The multi-level refusal is interim (`specs/hydro-coupling-source-terms.md:193-203`; no fine-covered mask). Separately: is multi-rank correctness to be verified at all, given VER-01 pins NPROCS 1? Blocks T43.
- **D5 — HYD-06 details the spec leaves open.** Whether √γ, α and p^t are taken at the cell centre or the packet position; boundary vertices with fewer than eight in-domain cells; which "end-of-step population" applies (TmunuBaseX groups run per RK stage inside ODESolvers_PostStep while transport runs after ODESolvers_Solve); the recorded double-counting question (spec :386-392); the parfile churn of `INHERITS: TmunuBaseX`. Blocks T24.
- **D6 — Shape of `trp-overlap-consistency`:** how one harness run hosts two populations with different thresholds and an identical prelude. Shapes T11.
- **D7 — Multi-tile coverage** for the ownership check: enable particle tiling in the benchmark or read "multi-tile" as satisfied by multi-box. Shapes T16.
- **D8 — `cadence-lag` mechanics:** provider of the trivial evolved state and of the fluid step-change (an MCNuX-side gated routine, since `TestMCNuX` is initial-data only); checksum format; whether the recovery leg is a harness parfile or a script gate. Shapes T20–T22.
- **D9 — Gate packaging.** Must the matrix's "gate: inspection/sweep" rows and the BLD-01/02/06 gates be committed, repeatable scripts, or is a recorded one-time demonstration enough? VSD:505-506 binds the criteria and frees the packaging. Decides whether T30, T31, T33–T36 are required or optional.
- **D10 — GPU runtime evidence.** CI is compile-only and no GPU runner exists; device execution of the RNG checks (T25) and of the suite (GPU-02) cannot be shown. VSD:554-560 already records GPU golden tolerances as deferred.
- **D11 — Table-mode coverage in CI.** Production tables are unavailable in CI and the corpus vendors no fixture copies. Shapes T02 and T37. Related: which benchmark arbitrates the table-source assumptions (stimulated absorption, chemical-potential rest mass, `specs/opacity-eos-evaluation.md:368-381`) if the equilibration benchmarks run in analytic mode.
- **D12 — Who edits `specs/` during the build.** VER rows for new harness tests (T19, T24, T28, T37, T48) and the validator fix (T42) all touch `specs/`.
- **D13 — Frozen kinematics on curved metrics (INT).** The cell-exit time uses the frozen episode-start velocity while the segment is RK4 (`src/mcnux_advance.hxx:398-399`, `:415`), so an exit can stop short of or overshoot the face; deposits pair the frozen p^t with the post-segment p_i (`:471`, `:515-516`). The spec says episodes begin "exactly" at cell entry and does not say which p_i the exchange uses. No test observes either.
- **D14 — Smaller interpretive questions.** GPU-02: are host-side fixture seeders allowed (`src/mcnux_geodesic.cxx:361-386, 448-475, 546-574`)? GPU-11: does the opt-in `test_clamp_diag` report satisfy "surfaced as an observable runtime diagnostic", and should `MCNuX_TrpAlphaDiag`'s evaluations count (`src/mcnux_emission.cxx:974-977`)? TRP-04: the diagnostic evaluates α at bin centres while events use the packet's ν, and `trp-alpha-select` exercises the rule's branches by species, not by cell. PKT-05: is golden parity plus wrapper selftests accepted as the draw-map audit, or is a literal (q, e, k) trace wanted? GPU-04: the id-contract check does not observe immutability directly. The face-aware driver takes the remainder in one step on reaching its 64-sub-step cap with no count or warning (`src/mcnux_geodesic.hxx:507, 548`).

Spec-repair candidates (text defects; code follows a documented reading):

- **S1 — CNV-04 tolerance.** The spec requires 1e-14 agreement with 10-digit pinned values (`specs/conventions-and-units.md:123, 129`; VSD:391), which is unattainable; code uses `rtol_pinned = 1e-9` (`src/mcnux_units.hxx:35-44`).
- **S2 — CNV-03 "exactly five" constants.** Code carries a sixth, Planck h (`src/mcnux_units.hxx:95-101, 160`), justified by `specs/opacity-eos-evaluation.md:356-361`.
- **S3 — Packet id wording.** The specs say q is the raw `idcpu` with bit 63 never set (`specs/rng-and-statistical-acceptance.md:42`; `specs/packet-representation-and-sampling.md:65`; GPU-04). AMReX stores the validity sign in bit 63, so the code draws with a repacked `(cpu << 39) | id` (`src/mcnux_emission.hxx:260-286`), documented there as a deliberate clarification.
- **S4 — Seed width.** The spec makes S a uint64 runtime parameter; `rng_seed` is a non-negative 32-bit `CCTK_INT` (`MCNuX/param.ccl:501-504`). Both pinned seeds fit. Widen the parameter or amend the spec.
- **S5 — Non-durable provenance.** VSD:538 cites `.build/schwarzschild-pt/build.md`, an untracked path.
- **S6 — Interface conventions still pending an owner:** unit of `HydroBaseX::rho`, the velocity convention (code uses a Valencia lift no spec pins, `src/mcnux_fluid.hxx:34`), and the partner densitization factor (`specs/hydro-coupling-source-terms.md:393-403`); Iso total vs transport rate, energy nodes as bin edges, inversion hard failure (`specs/opacity-eos-evaluation.md:387-409`).
- **S7 — Unverified ulp-level range claim.** A clamped ρ or T passes through pow10, a unit division and log10 again (`src/mcnux_table_range.hxx:111-124`), so it could land one ulp outside a log axis, against "no evaluated coordinate ever lies outside the common range". No test checks it.
- **S8 — CLAUDE.md wording drift (owner's file).** Idioms names only `for_each_packet_tile`; most sites use the sibling `for_each_packet_tile_raw` (`src/mcnux_gather.hxx:333-349`).
- **S9 — Recovery gate has no matrix leg.** The new `recovery_transport_{abort,ok}` gate in `specs/particle-container-and-gpu.md` is not yet referenced from the [MCNX-GPU-04] row of the VSD coverage matrix, and `validate_specs.sh` has not been run since the spec edit.

## Discovered since last plan

- [ ] N01 — Per-test golden-file floor: fail when a test compares fewer files than expected
  - spec: specs/verification-suite-design.md (VER-01; discovery rule VSD:347-354); specs/build-and-integration.md (BLD-05)
  - tests: `test.sh` (or a companion check) exits nonzero when a harness test passes vacuously against an empty golden dir ("0 files identical"), and when a run produces a diagnostic output that its existing golden dir lacks; the deliberate capture step stays possible through an explicit switch; passes on the current tree. Programmatic, with planted-violation fixtures as in T01.
  - notes: found while building T01 — the T01 floor counts tests, not compared files, so an empty golden dir still passes and a produced output missing from a golden dir is not flagged (both documented in CLAUDE.md Testing as manual checks). The per-test identical-file counts are in the harness summary/log; the expected set per test has no declared source yet, so deciding that is part of the scope.

- [ ] N02 — Non-finite coefficient guard for the analytic source
  - spec: specs/neutrino-matter-interactions.md (INT-05); specs/opacity-eos-evaluation.md (analytic mode) — no line says whether the guard is table-only; settling that (spec edit if needed) is part of the scope
  - tests: either a non-finite analytic coefficient (`kappa_a0`, `kappa_s0`, `eta_scale` or a derived value) is refused — at PARAMCHECK with an abort/ok gate pair, or through the episode audit slot with an appended selftest row on the flag — or the spec records that the analytic source needs no guard; all existing goldens and gates unchanged. Programmatic.
  - notes: found while building T03 — the non-finite predicate in `episode_coefficients()` (`src/mcnux_advance.hxx`) is gated on the Table source (pre-existing behaviour, kept bitwise); selftest row 203 pins that the analytic source raises no flag, so that row changes if the guard is widened. An eta-only non-finite case has no fixture either.

- [ ] N03 — Diffusion inversion cost: replace the 64-step bisection with a safeguarded Newton step, only on profile evidence
  - spec: specs/trapped-regime-treatment.md (TRP-08, :219-247; inversion freedom :426-428)
  - tests: selftest rows 204..215 unchanged and passing (the 1e-12 bound in r̃, the causal cap, the exact atom); a profile or timing of a diffusion-dominated run recorded before and after shows the gain; all goldens that depend on the inversion either unchanged or recaptured with the reason stated. Programmatic.
  - notes: found while building T04 — `diffusion_invert` (`src/mcnux_diffusion.hxx`) evaluates erf/erfc + exp up to 64 times per diffusion episode. Not worth doing before T09 wires the operator in and a profile shows it; a root change at the ulp level would move every diffusion golden, so do it before T10's captures or not at all without evidence. Derivative is `(4/√π) x² exp(−x²)`; keep the bracket and reject non-finite or out-of-bracket steps (shape at `src/mcnux_geodesic.hxx:609-631`).

- [ ] N04 — Selftest battery capacity: raise the 256-row cap before the remaining row tasks exhaust it
  - spec: specs/verification-suite-design.md (selftest battery rows; no spec fixes the capacity — confirm, and if one does, repairing it is part of this item)
  - tests: the battery capacity in `src/mcnux_selftest.hxx:47` is raised (e.g. to 512) with `unit-selftest` golden byte-identical (capacity is not an output); a size mismatch between the rows run and `MCNuX/interface.ccl:61` SIZE still aborts; `test.sh` 31/31.
  - notes: found while building T05 — 228 of 256 slots are used (after T06) and the plan's own estimate is that the remaining row tasks need roughly 30, so 28 free slots leaves no margin. Do this before whichever row task would cross 256 rather than discovering it mid-task.

- [ ] N05 — Harness blind spot: an output with more rows than its golden still passes
  - spec: specs/verification-suite-design.md (VER-01; discovery rule VSD:347-354); specs/build-and-integration.md (BLD-05)
  - tests: first reproduce (a golden TSV truncated by its last row against an unchanged run) and record whether the harness passes, and whether a golden with an extra row passes; then `test.sh` (or the N01 companion check) exits nonzero when a produced file and its golden differ in row count; passes on the current tree. Programmatic, planted-violation fixtures as in T01.
  - notes: found while building T06 — the single-test capture run reported `unit-selftest` as passed while the golden had 228 lines and the output 229, so appended selftest rows are not checked by the harness until recaptured (a failing new row would also go unseen; the recapture `diff` is the only guard today). Observed once, not investigated; same family as N01 and best done with it.
