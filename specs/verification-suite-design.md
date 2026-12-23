# Verification suite design

> Technical leaf spec. Self-contained: an agent can implement the MCNuX verification
> suite — the `TestMCNuX` sibling test thorn, the analytic opacity mode, the benchmark
> set in the Cactus regression-harness format, and the requirement coverage matrix —
> from this file alone. It restates only the conventions it uses and references
> [conventions-and-units](./conventions-and-units.md) (units, constants, species) and
> [rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md) (seeds, packet
> counts, the 4σ bar) for the rest. `README.md` is canonical if any restated convention
> here conflicts with it.

## Purpose & scope

This spec designs how MCNuX is verified — the concrete test infrastructure and the
closure of that infrastructure over every correctness requirement in the corpus:

- The **`TestMCNuX` sibling test thorn**: analytic backgrounds provided through the
  base thorns' native parameter-extension idiom (`SHARES:` + `EXTENDS KEYWORD`), with
  the exact background formulas — Schwarzschild spacetime, uniform-sphere and
  equilibration-box hydro profiles — restated in the corpus's own 3+1 notation.
- The **analytic (gray) opacity mode**, a first-class MCNuX physics capability
  (parameter-selected opacity source), with its binding per-species formulas. It is the
  νx coverage mechanism (tabulated νx emission is identically zero,
  [opacity-eos-evaluation](./opacity-eos-evaluation.md)) and the trapped-regime
  equilibration harness.
- The **deterministic benchmark set** in the Cactus regression-harness format —
  `<thorn>/test/<name>.par` plus a same-named directory of golden TSV/norm data, diffed
  at the harness defaults `ABSTOL=RELTOL=1e-12` — including Schwarzschild `p_t`
  conservation, fixed-seed single-rank reproducibility runs, and the α → 1 limit check
  of [trapped-regime-treatment](./trapped-regime-treatment.md).
- The **statistical benchmark reduction**: every N-sigma Monte Carlo check is computed
  by an analysis routine into numeric norm/TSV outputs, so statistical acceptance also
  reduces to deterministic golden data at the pinned seed.
- The **coverage matrix** — the closure list over every `[MCNX-XXX-NN]` requirement id
  declared anywhere in the corpus, mapping each id to the check(s) that verify it.

Out of scope:

- The correctness requirements themselves — each is owned by the spec whose code its
  id carries (see the coverage matrix; the id prefix names the owner).
- The build and dependency contract, the pinned test ThornList, and the
  production/test activation split — [build-and-integration](./build-and-integration.md)
  (this spec pins *what* the tests are; that spec pins how the configuration that runs
  them is assembled, and that golden data lives under `MCNuX/test/`).
- Implementing MCNuX or `TestMCNuX` (this corpus specifies; the Ralph loop implements),
  and modifying the flesh harness (consumed as-is).
- The RNG algorithm, seeds, packet counts, and the 4σ bar
  ([rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md)); the
  tabulated opacity contract ([opacity-eos-evaluation](./opacity-eos-evaluation.md)).

## Source of truth

Harness mechanics, output formats, and the test-thorn idiom are pinned from the flesh
and the CarpetX stack; the background formulas are corpus-derived closed forms
(standard textbook solutions restated in CNV notation, normative as written per
`README.md`). Reference artifacts:

- `flesh/lib/sbin/RunTestUtils.pl` — the regression harness: test discovery
  (`<thorn>/test/<name>.par` + same-named golden directory), whitespace-tokenized
  per-column diffing with strong failure at
  `|new − old| ≥ max(ABSTOL, RELTOL·max(|old|,|new|))`, defaults
  `ABSTOL = RELTOL = 1e-12`, tolerance resolution global → thorn `test.ccl` → per-test
  `TEST` block; `flesh/lib/sbin/RunTest.pl` — the runner.
- `CarpetX/CarpetX/test/test.ccl` — the single global `EXTENSIONS tsv` declaration
  that makes `.tsv` golden files recognized for every thorn in the ThornList.
- `CarpetX/CarpetX/src/io/io_tsv.cxx`, `CarpetX/CarpetX/src/io/io_norm.cxx` — the
  deterministic TSV line-cut and norm-table writers (`out_tsv_vars`, `out_norm_vars`)
  whose outputs are the golden formats.
- `CarpetX/WaveToyX/test/standing.par` — the worked harness example this suite's
  parfiles mirror; `CarpetX/TestODESolvers/test/test.ccl` — the per-test tolerance
  block precedent (any non-default tolerance carries an in-file justification).
- `CarpetX/ADMBaseX/param.ccl` — ADMBaseX owns the RESTRICTED keywords `initial_data`
  (default `"Cartesian Minkowski"`), `initial_lapse` (default `"one"`), `initial_shift`
  (default `"zero"`); `CarpetX/ADMBaseX/schedule.ccl` — the `ADMBaseX_InitialData` and
  `ADMBaseX_InitialGauge` hook groups and the keyword-conditional scheduling of the
  base thorn's own initializers. Minkowski needs no new code.
- `CarpetX/HydroBaseX/param.ccl` — HydroBaseX owns the RESTRICTED keyword
  `initial_hydro` (sole base choice `"vacuum"`); `CarpetX/HydroBaseX/schedule.ccl` —
  the `HydroBaseX_InitialData` hook group `TestMCNuX` schedules into;
  `CarpetX/HydroBaseX/interface.ccl` — the cell-centered fluid variables the profiles
  populate.
- `flesh/lib/sbin/parameter_parser.pl` and `flesh/lib/sbin/ImpParamConsistency.pl` —
  the flesh's `EXTENDS KEYWORD` machinery (a sharing thorn adds ranges to another
  implementation's RESTRICTED keyword); external-extension evidence in the stack:
  `CarpetX/CarpetX/par/brill-lindquist-write.par` sets
  `ADMBaseX::initial_data = "Brill-Lindquist"`, a value absent from ADMBaseX's own
  choice list (see Open questions).

| Pinned id | Informational gloss |
|---|---|
| arXiv:1708.08452v2 | Foucart 2018, MNRAS 475, 4186 — GR-MC methods paper; precedent for analytic-opacity validation problems and the source of the restated transport equations the benchmarks exercise |
| arXiv:1903.09273v1 | Miller, Ryan, Dolence 2019 — νbhlight; analytic-opacity cooling/equilibration test precedent |
| arXiv:1505.05119v1 | Ryan, Dolence, Gammie 2015, ApJ 807, 31 — bhlight; optically-thin analytic cooling test precedent |
| arXiv:1507.03606v2 | Richers et al. 2015, ApJ 813, 38 — Sedonu; blackbody emission/equilibration test precedent |

## Inputs & outputs

### Suite artifact shape

| Artifact | Location | Content |
|---|---|---|
| benchmark parameter files | `MCNuX/test/<name>.par` (the MCNuX thorn's `test/` directory; [build-and-integration](./build-and-integration.md) owns the location pin) | one per benchmark below; ActiveThorns line activates `TestMCNuX` where a non-trivial background is needed |
| golden data | `MCNuX/test/<name>/` | committed TSV line-cuts and `norms/*.tsv` tables produced by the CarpetX writers at the primary seed |
| tolerance config | `MCNuX/test/test.ccl` | `NPROCS 1` for every test; per-test `TEST` blocks only where a non-default tolerance is justified in-file |
| `TestMCNuX` thorn | sibling thorn in the MCNuX repository | initial-data extensions only ([MCNX-VER-02]); no transport physics, no output machinery of its own |
| non-harness gates | CI scripts / compile-time asserts (uncommitted to `specs/`); the non-harness script gates (currently `agent_scripts/gate_paramcheck.sh`, with parameter files under `agent_scripts/gates/`), whose parameter files may activate `TestMCNuX` | build gates, inspection gates, the deliberately-aborting script gates of [MCNX-VER-06] (a deliberately-aborting run cannot be a harness test — the harness treats nonzero exit as failure) |

Outputs: harness verdicts (every benchmark passes against its golden data), plus the
gate results. Statistical checks output their standardized deviations as numeric data
(see [MCNX-VER-07]); nothing in the suite requires human judgment to score.

### Analytic opacity mode parameters (per species s ∈ {νe, ν̄e, νx})

| Parameter | Meaning | Units / range |
|---|---|---|
| `kappa_a0(s)` | constant absorption opacity | cm⁻¹, ≥ 0 |
| `kappa_s0(s)` | constant elastic scattering opacity | cm⁻¹, ≥ 0 |
| `eta_scale(s)` | emissivity scale on the Kirchhoff form | dimensionless, ≥ 0 (1 = equilibrium Kirchhoff; 0 = absorption-only medium) |

## Correctness requirements

- **[MCNX-VER-01] Harness-format contract.** Every runnable MCNuX verification
  benchmark is a Cactus regression test: `MCNuX/test/<name>.par` plus the same-named
  golden directory of CarpetX TSV/norm outputs, discovered and diffed by the flesh
  harness (`flesh/lib/sbin/RunTestUtils.pl`) at the defaults `ABSTOL=RELTOL=1e-12`;
  `.tsv` recognition comes from the CarpetX `EXTENSIONS tsv` declaration. Every test
  runs `NPROCS 1` (single rank — the exact-reproducibility mode of
  [rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md)). Golden data
  is generated at the primary seed `1296518744`; a tolerance different from the
  1e-12 defaults is admissible only via a per-test `TEST` block carrying an in-file
  justification (the `CarpetX/TestODESolvers/test/test.ccl` precedent).

- **[MCNX-VER-02] `TestMCNuX` thorn design (the native extension idiom).**
  `TestMCNuX` is a sibling thorn in the MCNuX repository whose sole job is analytic
  initial data; it is specified here (no 14th spec file) and never activated outside
  test parameter files ([build-and-integration](./build-and-integration.md) owns that
  pin). Binding design:

  - `param.ccl` uses the base thorns' native extension idiom — `SHARES: ADMBaseX` with
    `EXTENDS KEYWORD initial_data` adding the value `"Schwarzschild"` and
    `EXTENDS KEYWORD initial_lapse` adding `"Schwarzschild"`; `SHARES: HydroBaseX`
    with `EXTENDS KEYWORD initial_hydro` adding `"uniform sphere"` and
    `"equilibration box"`. The quoted keyword values are binding (parameter files and
    golden data reference them); `TestMCNuX`'s own parameter names (masses, radii,
    profile values) are free but must cover every symbol in [MCNX-VER-03] and
    [MCNX-VER-04]. The Schwarzschild shift needs no extension: ADMBaseX's default
    `initial_shift = "zero"` is the exact solution's shift.
  - `schedule.ccl` schedules the writers into the base thorns' empty hook groups,
    conditional on the keyword values: the metric/curvature writer
    `IN ADMBaseX_InitialData`, the lapse writer `IN ADMBaseX_InitialGauge`, the hydro
    writers `IN HydroBaseX_InitialData` — with complete WRITES declarations
    (`(everywhere)`), per [carpetx-thorn-integration](./carpetx-thorn-integration.md)
    [MCNX-CTX-04].
  - `TestMCNuX` contains no transport physics, no output machinery, and writes only
    ADMBaseX/HydroBaseX variables through the extension groups above. Minkowski
    backgrounds use no `TestMCNuX` code at all: `ADMBaseX::initial_data` defaults to
    `"Cartesian Minkowski"` with lapse-one/shift-zero initializers scheduled by the
    base thorn itself.

- **[MCNX-VER-03] Schwarzschild background (exact formulas, normative).** The
  `"Schwarzschild"` initial data is the Schwarzschild solution of mass `M` in
  **isotropic coordinates** (corpus-derived closed form in CNV 3+1 notation; static,
  `∂_t g_μν = 0`):

  ```text
  r = √(x² + y² + z²) ,   ψ = 1 + M/(2r)
  γ_ij = ψ⁴ δ_ij ,   K_ij = 0 ,   β^i = 0
  α = (1 − M/(2r)) / (1 + M/(2r))
  ```

  with `M` a `TestMCNuX` parameter (default 1, geometrized units). The horizon sits at
  isotropic `r = M/2` (areal radius 2M); the formulas are valid and the writers are
  exercised only for `r > M/2` — every pinned benchmark places its computational
  domain entirely in `r > M/2` (an offset box; behavior at `r ≤ M/2` is unspecified
  and unreachable in the pinned parfiles). Because the metric is static and `β^i = 0`,
  the covariant energy `p_t = −α² p^t` of every packet is exactly conserved along
  continuum geodesics ([geodesic-propagation](./geodesic-propagation.md)
  [MCNX-GEO-05]) — the property the `schwarzschild-pt` benchmark measures. Writers
  must reproduce these closed forms at every grid point to the machine tier (`~1e-14`
  relative).

- **[MCNX-VER-04] Hydro test profiles (exact formulas, normative).** Both profiles
  set the fluid at rest (`velˣ = velʸ = velᶻ = 0`, i.e. `u^μ = (1/α, 0, 0, 0)`
  normalized against the active metric) and populate `HydroBaseX::temperature` **in
  MeV** — the test-side exercise of the interface requirement of
  [hydro-coupling-source-terms](./hydro-coupling-source-terms.md) [MCNX-HYD-04].
  With `(ρ₀, T₀, Yₑ₀)` and `(ρ_amb, T_amb, Yₑ_amb)` `TestMCNuX` parameters
  (ρ in g/cm³, T in MeV, Yₑ dimensionless) and sphere center `x₀^i` and radius `R_s`
  in geometrized coordinates:

  ```text
  uniform sphere:      (ρ, T, Yₑ)(x) = (ρ₀, T₀, Yₑ₀)      if |x − x₀| ≤ R_s
                                       (ρ_amb, T_amb, Yₑ_amb)  otherwise
  equilibration box:   (ρ, T, Yₑ)(x) = (ρ₀, T₀, Yₑ₀)      everywhere
  ```

  All other HydroBaseX variables the writer touches (`eps`, `press`, `entropy`,
  `Bvec`, vector potentials) are set to zero — MCNuX transport reads only
  `(ρ, T, Yₑ, vel)`. Discontinuity convention at the sphere surface: the cell-centered
  value is the profile evaluated at the cell center (no volume-fraction smoothing).

- **[MCNX-VER-05] Analytic (gray) opacity mode (first-class capability; formulas
  normative).** MCNuX carries a parameter-selected opacity source: the production
  weaklib tables ([opacity-eos-evaluation](./opacity-eos-evaluation.md)) or the
  analytic mode below, feeding the identical per-species coefficient interface
  (κ_a, κ_s, η per single species, g = 1). This is a physics capability, not test
  scaffolding — constant-opacity benchmarks are how the reference codes validate
  (arXiv:1708.08452 §3; arXiv:1903.09273; arXiv:1505.05119; arXiv:1507.03606) — and
  it is internal by necessity: opacity evaluation happens inside MCNuX's device
  kernels, and the weaklib table schema cannot express νx emissivity. The binding
  formulas, per species s, with E and T in MeV:

  ```text
  κ_a(s, E) = κ_a0(s)
  κ_s(s, E) = κ_s0(s)
  η(s, E)   = η_scale(s) · c κ_a0(s) · 4πE³/(hc)³ · 1/(exp(E/T) + 1)
  ```

  (units as the coefficient interface: κ in cm⁻¹, η in MeV cm⁻³ s⁻¹ MeV⁻¹; constants
  `c = 2.99792458e10 cm/s`, `hc = 1.239841984e-10 MeV cm` — the same pins as
  [opacity-eos-evaluation](./opacity-eos-evaluation.md)). `η_scale = 1` gives exact
  Kirchhoff equilibrium at μ_ν = 0 (equilibrium spectral energy density
  `J_eq(E) = η/κ_a · 1/c = 4πE³/(hc)³ · f_eq(E)`, the analytic target of the
  equilibration benchmarks); `η_scale = 0` gives an absorption-only medium (beam
  benchmarks). The analytic mode is the **νx coverage mechanism**: `κ_a0(νx) > 0`
  and `η_scale(νx) = 1` exercise νx emission, absorption, and the g = 4 creation
  factor, none of which the tables can reach; it is likewise the **trapped-regime
  harness** — the relabeling of
  [trapped-regime-treatment](./trapped-regime-treatment.md) applies to the analytic
  coefficients identically (a pure post-map on the coefficient interface). Everything
  downstream of the coefficient interface (sampling, events, tallies, RNG) is
  identical in both modes.

- **[MCNX-VER-06] Deterministic benchmark set (binding).** The suite contains at
  least the following harness benchmarks, each fixed-seed (`1296518744`) and
  single-rank, each archiving golden TSV/norm data at `ABSTOL=RELTOL=1e-12`:

  | Benchmark | Setup | Primary checks |
  |---|---|---|
  | `unit-selftest` | Minkowski, no transport; `MCNuX::run_selftests = yes` runs the self-test battery at initial time and writes one row per named check (measured error, pass flag) as TSV | the battery of [MCNX-VER-08]'s matrix: RNG KAT vectors and [0,1) closed forms, conversion-factor recomputation and round-trips, νx mapping and relabeling identities, monotonicity tripwire, tetrad/null identities, Tmunu closed forms, sign fixtures, range-policy fixtures, inversion-protocol fixtures, `sizeof(amrex::Real) == 8` |
  | `minkowski-freestream` | Minkowski, pinned initial packets, zero opacities | straight lines at `\|dx/dt\| = 1`, `p_i` constant to machine tier per step, flat-spacetime exactness of [geodesic-propagation](./geodesic-propagation.md) [MCNX-GEO-04] |
  | `schwarzschild-pt` / `schwarzschild-pt-dt2` / `schwarzschild-pt-dt4` | `TestMCNuX` `"Schwarzschild"` (M = 1), fixed 32³ grid on `[2, 130]³` (`dx = 4M`, entirely in `r > M/2`), no interactions; pinned 8-packet fixture at isotropic `r ∈ [6M, 10M]`, integrated for `T = 100M`; three legs at `Δt = M/4, M/8, M/16` (re-pinned at golden capture from the original `h = M/16` base — see Open questions), harness tests `schwarzschild-pt`/`-dt2`/`-dt4` with golden `mcnux_packet_diag` TSVs; per-packet `p_t` written as TSV | `p_t` drift `\|p_t(T) − p_t(0)\|/\|p_t(0)\| ≤ 1e-5` for every trajectory at the base leg `Δt = M/4` (design bound — see Open questions; measured ≤ 6.9e-11, ~5 orders of margin); the three legs show convergence order ≥ 2 of the drift — the order requirement is never re-pinnable (measured: every per-packet order ≥ 2.88, max-norm orders 3.98/4.02) ([MCNX-GEO-04], [MCNX-GEO-05]) |
  | `emission-fixedseed` | equilibration box, analytic mode, one emission-only step | exact packet set (ids, states) golden; bin-center energies; count law; creation draw-map audit ([packet-representation-and-sampling](./packet-representation-and-sampling.md) [MCNX-PKT-05]) |
  | `interactions-fixedseed` | uniform sphere, analytic mode, pinned small population, several steps; per-packet event log written as TSV | episode structure and draw-map audits ([MCNX-INT-06]), discreteness, elasticity identities, id retirement, ledger closure per step; this run never meets the diffusion criterion of [MCNX-TRP-06], so its golden data does not depend on the diffusion branch |
  | `ownership-multibox` | Minkowski, ≥ 2 boxes per rank, packets crossing box boundaries | after-step ownership invariant; the recorded bounded-motion audit (derived bound and measured per-step maximum excursion archived as golden data, measured ≤ derived in every step); scheduling counter showing exactly one invocation per traversal of the routine's schedule bin (per `CCTK_EVOL` iteration for in-step routines), independent of the number of patches, levels and boxes, never per box or tile ([MCNX-GPU-05], [MCNX-GPU-06], [MCNX-CTX-03]) |
  | `cadence-lag` | uniform sphere, analytic mode, with ODESolvers evolving a trivial state; transport-step counter and source-tally checksums as norms | transport advances exactly once per `CCTK_EVOL` iteration; injected fluid step-change at iteration n first affects source reads at n+1; checkpoint/recovery leg reproduces partner-visible values ([MCNX-CTX-05], [MCNX-HYD-01], [MCNX-HYD-03]) |
  | `trp-alpha-limit-explicit` / `trp-alpha-limit-relabeled` | equilibration box, analytic mode; the second parfile enables the relabeling with the fixed-α override pinned to α = 1 | the α → 1 limit check of [trapped-regime-treatment](./trapped-regime-treatment.md) [MCNX-TRP-05]: both parfiles are diffed against the **same golden numbers** (generated from the explicit run), so any divergence at α = 1 fails the harness at 1e-12; a fixed α = 1 run is outside the selection rule, so the `κ_a′Δt_c ≤ ξ` diagnostic of [MCNX-TRP-04] does not apply to it |
  | `source-zero-add` | Minkowski, no packets; a synthetic deposit contributor runs after the zero point of the source terms | zero-then-add ordering, deposit signs and ledger closure; golden `rad_force`, `lepton_source` and ledger rows ([MCNX-HYD-02], [MCNX-HYD-03], [MCNX-HYD-05], [MCNX-CTX-04]) |
  | `schwarzschild-id` | `TestMCNuX` `"Schwarzschild"` writers only, no transport | golden metric, curvature and lapse fields; hosts the Schwarzschild closed-form leg of the Verification section ([MCNX-VER-02], [MCNX-VER-03]) |
  | `hydro-sphere-id` | `TestMCNuX` `"uniform sphere"` writer only, no transport | golden `rho`, `temperature` (MeV), `Ye`, `vel`, `eps`, `press`; hosts the hydro closed-form leg of the Verification section ([MCNX-VER-02], [MCNX-VER-04], [MCNX-HYD-04]) |
  | `hydro-sphere-gather` | packets on the uniform sphere | cell-centered fluid-state gather at the packet positions (containing cell); golden fluid diagnostic ([MCNX-INT-05], [MCNX-VER-04]) |
  | `emit-smoke` | small emission run | created packet set and ledger closure golden ([MCNX-PKT-02], [MCNX-PKT-03], [MCNX-PKT-05], [MCNX-HYD-05]) |
  | `absorb-smoke` | small run in which packets are absorbed | absorption applied as whole-packet removal with full-content deposit and id retirement; golden packet, source-term and ledger rows ([MCNX-INT-03], [MCNX-GPU-04], [MCNX-HYD-02], [MCNX-HYD-05]) |
  | `escape-freestream` | free-streaming packets leaving the outer boundary | per-species escape tallies golden ([MCNX-GPU-05], [MCNX-GPU-04]) |
  | `escape-episodes` | packets leaving the outer boundary through the episode driver | an escaped packet deposits nothing further; the ledger closes; golden packet, ledger and escape rows ([MCNX-GPU-05], [MCNX-HYD-05], [MCNX-INT-02]) |
  | `creation-remainder-freestream` / `creation-remainder-episodes` | newly created packets are transported from their creation time to the end of the step, by free streaming in the first parfile and by episodes in the second | golden packet, emission, creation, ledger and escape rows; limitation: no surviving packet crosses a cell face in this pair, so the pair does not verify face crossing in the remainder ([MCNX-PKT-03], [MCNX-INT-02]) |
  | `creation-remainder-escape` | packets created mid-step that leave the domain in the remainder of that step | golden ledger and escape rows ([MCNX-GPU-05], [MCNX-HYD-05], [MCNX-INT-02]) |
  | `emission-persist-freestream` | emission-only run over several steps | packets created in earlier steps are pushed along geodesics in later steps ([MCNX-GEO-01], [MCNX-GPU-05], [MCNX-PKT-03]) |
  | `clamp-diag` | synthetic tables with a pinned out-of-range fixture | exact per-axis clamp counts through the runtime channel ([MCNX-GPU-11], [MCNX-OPA-06]) |
  | `ghost-fold-driver-onebox` / `ghost-fold-driver-twobox` | episode-driver run on the same domain as one box and split into two boxes on one rank | deposits made past a box face reach the owning cell; both members are diffed against the one-box capture, the two-box member at harness tolerance, never bitwise ([MCNX-HYD-02], [MCNX-HYD-05], [MCNX-GPU-05], [MCNX-RNG-08]) |
  | `ghost-fold-emission-onebox` / `ghost-fold-emission-twobox` | emission run on the same domain as one box and split into two boxes on one rank | deposits made past a box face reach the owning cell; both members are diffed against the one-box capture, the two-box member at harness tolerance, never bitwise ([MCNX-HYD-02], [MCNX-HYD-05], [MCNX-GPU-05], [MCNX-RNG-08]) |
  | `trp-alpha-select` | relabeling with the selection rule active, cells in each branch of the rule | per-cell diagnostic every step (the bound `κ_a′Δt_c ≤ ξ`, bitwise α reproduction); golden diagnostic and ledger rows ([MCNX-TRP-04], [MCNX-HYD-05]) |
  | `trp-relabel-fixedseed` | the `trp-alpha-limit-relabeled` run with the selection rule active at α < 1 | golden packet, ledger, event-log and α-diagnostic rows that differ from the α = 1 leg `trp-alpha-limit-explicit`; a regression pin of both substitution sites (emission count law, event sampling), explicitly not the 4σ check of `stats-equilibration-relabeled` ([MCNX-TRP-01], [MCNX-TRP-02], [MCNX-TRP-04], [MCNX-HYD-05]) |
  | `trp-diffusion-fixedseed` | analytic mode, pinned small population in a scattering-dominated cell above the diffusion criterion (`κ_s′ Δt′_rem > τ_diff`), several steps; per-packet event log written as TSV | the deterministic diffusion-leg sibling of `interactions-fixedseed`: prelude handoff and regime decision on Δt′_rem ([MCNX-TRP-06]); at most one diffusion episode per (packet, step) and none without a prior performed scattering; constant five-draw audit ([MCNX-TRP-07]); causal cap ([MCNX-TRP-08]); two-leg position update with both legs summing to the remainder ([MCNX-TRP-09]); atom identity ([MCNX-TRP-10]); ledger closure per step ([MCNX-HYD-05]) |

  Checks whose pass condition is a deliberate abort are non-harness by necessity,
  because the harness scores any nonzero exit as failure. They run as the non-harness
  script gates (currently `agent_scripts/gate_paramcheck.sh`, with parameter files
  under `agent_scripts/gates/`). A gate pairs a deliberately-aborting parameter file
  with a valid twin that differs in exactly one parameter line; several aborting files
  may share one twin. The aborting file must exit nonzero at the stated abort point
  with the MCNuX error, and the twin must complete. The script gates include:

  | Gate | Abort point | Requirement |
  |---|---|---|
  | `subcycling_{yes,no}` | `CCTK_PARAMCHECK` | [MCNX-CTX-06] of [carpetx-thorn-integration](./carpetx-thorn-integration.md): `CarpetX::use_subcycling = yes` must abort |
  | `periodic_transport_{abort,ok}` | `CCTK_PARAMCHECK` | [MCNX-GPU-05], interim rule of [particle-container-and-gpu](./particle-container-and-gpu.md) |
  | `multilevel_emission_{abort,ok}`; `multilevel_{interactions,closure,deposit}_abort` sharing the valid twin `multilevel_freestream_ok` | `CCTK_PARAMCHECK` | [MCNX-PKT-02], [MCNX-HYD-05], interim rule of [packet-representation-and-sampling](./packet-representation-and-sampling.md) and [hydro-coupling-source-terms](./hydro-coupling-source-terms.md) |
  | `episode_cap_{driver,remainder}_{abort,ok}` | evolution time | [MCNX-INT-02] |
  | `excursion_bound_{push,driver,remainder}_{abort,ok}` | evolution time | [MCNX-GPU-05] excursion-bound clause |

  The configure-without-CarpetX failure ([MCNX-CTX-02]) is a separate, configure-time
  gate: it is required, but it is not a parameter-file pair and not part of that
  script. The gate list above is not exhaustive: the table-load lifecycle gates of
  [MCNX-GPU-08] use the same mechanism.

  Every harness test committed under `MCNuX/test/` is listed in the [MCNX-VER-06]
  table or the [MCNX-VER-07] set with the ids it verifies; a benchmark added beyond the
  binding set is listed in the same change.

- **[MCNX-VER-07] Statistical checks reduce to norm-based numeric golden data.**
  Every statistical (4σ) check in the corpus is computed by an MCNuX analysis routine
  that writes, per check: the estimate, the expected value, the standard error σ, and
  the standardized deviation `z = (estimate − expected)/σ`, as grid scalars/norm
  outputs in the same TSV/norm formats. Acceptance is `|z| ≤ 4` at the pinned packet
  count and seed — verified once when the golden data is created — and thereafter the
  archived z values are themselves golden numbers diffed at 1e-12 (a statistical check
  at pinned seed is deterministic; a code change that moves any estimator shows up as
  a golden diff even when `|z| ≤ 4` still holds). The binding statistical benchmark
  set contains at least:
  `stats-emission` (count law, emitted energy, isotropy, and the νx g = 4 leg —
  νx emitted energy = 4× the single-species analytic law), `stats-beam` (transmitted
  fraction `exp(−κ_a L)` through an `η_scale = 0` slab), `stats-scatterbox` (Poisson
  event counts and post-scatter isotropy), `stats-equilibration-explicit` /
  `stats-equilibration-relabeled` (spectrum and energy density against the analytic
  `J_eq` of [MCNX-VER-05], the relabeled leg at α < 1 with a measured event-count
  reduction), `stats-diffusion` (atom frequency vs `exp(−κ_s′ Δt′_rem)`;
  continuous-branch r̃ moments vs the normalized truncated analytic moments; sampled
  cos θ₂ distribution vs the restated θ₂ law of [MCNX-TRP-10]), and
  `trp-overlap-consistency` (the trapped-regime harness pinned just above and just
  below `τ_diff`; statistical comparison of the two populations' end-of-step
  position and direction distributions — both share the discrete prelude of
  [MCNX-TRP-06], so they differ only in how the step remainder is finished).
  Defaults `N_p = 1048576`, seed `1296518744` per
  [rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md); a benchmark
  pinning different values documents them in its parfile.

- **[MCNX-VER-08] Coverage matrix is the closure list.** The coverage matrix in the
  Verification section below lists **every** `[MCNX-XXX-NN]` requirement id declared
  in any coded spec's Correctness requirements section, and maps each to the named
  check(s) — benchmarks of [MCNX-VER-06]/[MCNX-VER-07], `unit-selftest` battery
  entries, or build/inspection/mechanical gates — that verify it. The matrix may not
  contain an id no spec declares (a phantom row), and no declared id may be absent
  (uncovered). `tools/validate_specs.sh` enforces both directions mechanically on
  every run; coverage grows by extending the matrix when a spec adds an id.

### Conventions restated (the subset this leaf uses)

- Signature `(−,+,+,+)`; lapse `α`, shift `β^i`, spatial metric `γ_ij`;
  `p_t = −α² p^t + β^i p_i`; geometrized units `G = c = M_sun = 1` for coordinates,
  M, Δt, and packet momenta. In [MCNX-VER-03] `α` is the lapse; the trapped-regime
  relabeling fraction α appears only in the `trp-*` and relabeled-benchmark rows.
- Microphysics: E and T in MeV, ρ in g/cm³, Yₑ dimensionless; `HydroBaseX::temperature`
  is populated in MeV by every test background; constants `c` and `hc` exactly as
  pinned by [conventions-and-units](./conventions-and-units.md) and
  [opacity-eos-evaluation](./opacity-eos-evaluation.md).
- Tolerance tiers per `README.md`: machine `~1e-14`, golden parity `1e-12`
  (`ABSTOL=RELTOL=1e-12` harness defaults), relaxed `1e-10` with stated rationale,
  exact for KATs/enumerations/event logs; statistical acceptance 4σ at `N_p = 1048576`,
  primary seed `1296518744`, secondary seed `20260730`.

## Verification

This spec's own correctness is verified by the suite existing in the pinned
shape and by mechanical closure:

- **Harness discovery (exact).** `flesh/lib/sbin/RunTestUtils.pl` discovers at least
  the benchmark set of [MCNX-VER-06] and [MCNX-VER-07] under `MCNuX/test/`
  (the set is a floor, not a closed list) and no harness test anywhere else; every
  harness test committed under `MCNuX/test/` is listed in the [MCNX-VER-06] table or
  the [MCNX-VER-07] set with the ids it verifies; a benchmark added beyond the binding
  set is listed in the same change; every parfile has
  its same-named golden directory; every test runs `NPROCS 1` and passes at the
  1e-12 defaults (or a justified per-test block).
- **Background closed forms (machine tier, `~1e-14`).** The closed-form leg
  is hosted by the background benchmarks `schwarzschild-id` and `hydro-sphere-id`; the
  equilibration-box profile is checked by the same leg in a benchmark that activates
  that profile (which one is free). The leg is an MCNuX-side gated check that reads the
  grid variables the `TestMCNuX` writers filled and compares them, at pinned grid
  points, with the closed forms of [MCNX-VER-03] and [MCNX-VER-04] restated
  independently (MCNuX never links `TestMCNuX`); its result rows are archived as golden
  data. On the Schwarzschild data it additionally
  checks the algebraic identity `α (1 + M/(2r)) = 1 − M/(2r)` and `γ_ij = ψ⁴ δ_ij`
  component-wise. Both identities and all profile values hold to `1e-14` relative at
  every sampled point. `unit-selftest` cannot host the leg (it runs on Minkowski with
  `TestMCNuX` inactive), and the 1e-12 golden parity of the written fields is the
  regression half of the check, not a substitute for it.
- **Analytic-mode identities (machine tier).** `η(s, E)/κ_a(s, E)` equals
  `η_scale · c · 4πE³/(hc)³ · f_eq(E)` to `1e-14` relative wherever `κ_a0 > 0`; the
  mode switch changes no downstream code path (verified by the α = 1-style identical
  golden data of a table-mode vs analytic-mode run pinned to identical coefficient
  values on a matched state).
- **Statistical-reduction audit (exact).** Every 4σ check named anywhere in the
  corpus appears as a z-score row in exactly one `stats-*` benchmark's golden data;
  `|z| ≤ 4` holds in every committed golden file.
- **α → 1 golden identity (exact / 1e-12).** The two `trp-alpha-limit` parfiles diff
  against byte-identical golden numbers, per [MCNX-VER-06].

### Coverage matrix (the closure list)

Every requirement id declared in the corpus, with the check(s) that verify it. Check
names: benchmarks per [MCNX-VER-06]/[MCNX-VER-07]; `selftest:` legs of
`unit-selftest`; `gate:` non-harness build/inspection/CI gates; `mech:` checks run by
`tools/validate_specs.sh` on every validator invocation.

| Id | Verified by |
|---|---|
| [MCNX-CNV-01] | selftest: tetrad/null/`p_t` identity legs (notation consistency exercised wherever equations are evaluated); mech: restated-equation needles |
| [MCNX-CNV-02] | selftest: unit round-trips (cgs ↔ code, MeV ↔ K); gate: no-runtime-unit-parameter source sweep |
| [MCNX-CNV-03] | selftest: factor recomputation from the five defining constants; gate: single-constant-set source sweep |
| [MCNX-CNV-04] | selftest: every derived factor recomputed to `1e-14` relative |
| [MCNX-CNV-05] | selftest: MeV→K applied at every WeakLibInterp call site (call-boundary fixtures, incl. NES/Pair); stats-equilibration-explicit |
| [MCNX-CNV-06] | selftest: species enumeration/lepton-number fixtures; stats-emission (νx g = 4 leg) |
| [MCNX-RNG-01] | selftest: Philox4x32-10 KAT vectors, host and device |
| [MCNX-RNG-02] | selftest: the three KAT vectors, exact word equality |
| [MCNX-RNG-03] | selftest: counter/key packing fixtures (pinned tuples → pinned words) |
| [MCNX-RNG-04] | selftest: [0, 1) closed forms (`u64 = 0, 2^11 − 1, 2^11, 2^64 − 1`) |
| [MCNX-RNG-05] | gate: inspection — no stateful-RNG call in any physics path; emission-fixedseed and interactions-fixedseed draw-map audits |
| [MCNX-RNG-06] | emission-fixedseed, interactions-fixedseed (run-twice bitwise identity of event logs); every deterministic golden benchmark |
| [MCNX-RNG-07] | all `stats-*` benchmarks (z-score reduction per [MCNX-VER-07]) |
| [MCNX-RNG-08] | gate: no bitwise cross-configuration assertion exists in the suite (inspection); norm-tolerance comparisons in `stats-*` cross-checks |
| [MCNX-PKT-01] | emission-fixedseed (exact packet-set golden); interactions-fixedseed (id/weight immutability) |
| [MCNX-PKT-02] | stats-emission (count law and g = 4 leg); emission-fixedseed (floor/Bernoulli determinism); emit-smoke; gate: multi-level refusal `multilevel_emission_{abort,ok}` (interim) |
| [MCNX-PKT-03] | emission-fixedseed (bin-center exactness, weight `E_p/ν`, position/time draws) |
| [MCNX-PKT-04] | selftest: static-flat tetrad identity, null and ν-recovery identities; stats-emission isotropy |
| [MCNX-PKT-05] | emission-fixedseed draw-map audit (exact `(q, e, k)` trace) |
| [MCNX-PKT-06] | stats-emission (per-species aggregate over all cells and energy bins: count, energy through the `E_p` identity, isotropy moments) |
| [MCNX-GEO-01] | schwarzschild-pt (drift + convergence legs); minkowski-freestream |
| [MCNX-GEO-02] | selftest: null-closure identity `α²(p^t)² = γ^{ij} p_i p_j`; schwarzschild-pt |
| [MCNX-GEO-03] | selftest: linear-field gather exactness (values and derivatives) |
| [MCNX-GEO-04] | minkowski-freestream (flat exactness); schwarzschild-pt Δt-convergence legs (order ≥ 2) |
| [MCNX-GEO-05] | schwarzschild-pt (`p_t` drift ≤ 1e-5 at base `Δt = M/4`, measured ≤ 6.9e-11; convergent at order ≥ 2 across the `M/4, M/8, M/16` legs) |
| [MCNX-INT-01] | stats-beam (`exp(−κ_a L)`); interactions-fixedseed (episode kinematics audit) |
| [MCNX-INT-02] | interactions-fixedseed (episode/competition audit); stats-scatterbox (Poisson counts); gate: `episode_cap_{driver,remainder}_{abort,ok}` |
| [MCNX-INT-03] | interactions-fixedseed (discreteness: weights never change, whole-packet removal); stats-beam |
| [MCNX-INT-04] | selftest: elasticity/null identities per scattering event; stats-scatterbox isotropy |
| [MCNX-INT-05] | selftest: coefficient provenance parity (event-side κ equals coefficient-interface value bitwise) |
| [MCNX-INT-06] | interactions-fixedseed draw-map audit |
| [MCNX-TRP-01] | trp-alpha-limit-explicit; trp-relabel-fixedseed (deterministic α < 1 pin); stats-equilibration-explicit |
| [MCNX-TRP-02] | selftest: relabeling formulas and the two invariants (`η′/κ_a′ = η/κ_a`, `κ_a′ + κ_s′ = κ_a + κ_s`); trp-relabel-fixedseed (both substitution sites at α < 1) |
| [MCNX-TRP-03] | selftest: convention tripwire (monotonicity of κ_a′ and κ_s′ in α) |
| [MCNX-TRP-04] | selftest: α-selection rule reproduction; per-cell `κ_a′Δt_c ≤ ξ` diagnostic with the selection rule active in trp-alpha-select, trp-relabel-fixedseed and stats-equilibration-relabeled |
| [MCNX-TRP-05] | trp-alpha-limit-explicit vs trp-alpha-limit-relabeled (identical golden numbers) |
| [MCNX-TRP-06] | trp-diffusion-fixedseed (prelude handoff, regime decision on Δt′_rem); trp-overlap-consistency |
| [MCNX-TRP-07] | trp-diffusion-fixedseed draw-map audit (constant five draws) |
| [MCNX-TRP-08] | stats-diffusion (atom frequency; r̃ moments); trp-diffusion-fixedseed (causal cap) |
| [MCNX-TRP-09] | trp-diffusion-fixedseed (two-leg position update; machine-tier f_free-limit identities) |
| [MCNX-TRP-10] | stats-diffusion (cos θ₂ distribution); trp-diffusion-fixedseed (machine-tier atom identity: cos θ₂ = 1) |
| [MCNX-OPA-01] | selftest: kernel parity — MCNuX values vs directly-invoked WeakLibInterp `_Point` kernels, bitwise, all five families (for Iso, the kernel moment `Φ₀`, not `κ_s`) |
| [MCNX-OPA-02] | selftest: Kelvin call-boundary fixtures at every family (incl. NES/Pair) |
| [MCNX-OPA-03] | selftest: log10-ownership fixtures (raw vs pre-logged argument parity) |
| [MCNX-OPA-04] | selftest: Kirchhoff-closure identity; selftest: elastic-opacity normalization (`κ_s = 4πE²Φ₀` to `1e-14`, electron types); gate: production-table `κ_s` magnitude check (within a factor 1.5 of the independent free-nucleon neutral-current estimate; skipped when the tables are absent); stats-equilibration-explicit (spectrum → f_eq) |
| [MCNX-OPA-05] | selftest: νx mapping identities (zeros exact; ½-mean to `1e-14`) |
| [MCNX-OPA-06] | selftest: range-policy fixtures (transparency floor, clamping, no-NaN, clamp counters); clamp-diag (runtime per-axis clamp counts) |
| [MCNX-OPA-07] | selftest: inversion-protocol fixtures (`Error ≠ 0 ⇒ T = 0` surfaced and rejected by the usability predicate); the test-mode hard failure is verified with the first inversion consumer (none exists in the baseline) |
| [MCNX-OPA-08] | mech: snapshot anchoring against the committed `.h5ls` fixtures, re-run every validator invocation |
| [MCNX-HYD-01] | cadence-lag (checkpoint/recovery leg); gate: validity-machinery run (complete READS/WRITES) |
| [MCNX-HYD-02] | selftest: sign fixtures (single-event ledger entries); interactions-fixedseed ledger closure |
| [MCNX-HYD-03] | cadence-lag (zero/add/read ordering); gate: contributor-split meta-test + poison/checksum run |
| [MCNX-HYD-04] | cadence-lag (one-step lag); MeV interface exercised by every `TestMCNuX` background ([MCNX-VER-04]), hydro-sphere-id among them; gate: coupled-configuration checklist in [hydro-coupling-source-terms](./hydro-coupling-source-terms.md) (Verification) |
| [MCNX-HYD-05] | per-step five-channel ledger-closure diagnostic in every deterministic benchmark (relative 1e-13); gate: multi-level refusal `multilevel_{interactions,closure,deposit}_abort` (interim) |
| [MCNX-HYD-06] | selftest: Tmunu closed forms (one-packet cell value; uniform and linear `q` fields; vertex-total identity) |
| [MCNX-HYD-07] | gate: output-surface audit (MCNuX writes only its own variables + the optional TmunuBaseX contribution); mech: D15 no-GRMHD-citation sweep |
| [MCNX-GPU-01] | gate: compile-time layout pin (`ParticleContainerPureSoA` static_assert; trivially-copyable tile view) |
| [MCNX-GPU-02] | gate: GPU-backend build of every per-packet operator as device kernels + by-value POD capture inspection |
| [MCNX-GPU-03] | gate: compile-time schema check (one SoA component per physical component, binary64); emission-fixedseed |
| [MCNX-GPU-04] | interactions-fixedseed id-contract leg (uniqueness, immutability, retirement, bit 63 clear) |
| [MCNX-GPU-05] | escape-freestream, escape-episodes, creation-remainder-escape (escape-tally clause: per-species escape tallies at the outer boundary); ownership-multibox (`OK()`-style placement check after every step; recorded bounded-motion audit); always-on excursion check with gate: `excursion_bound_{push,driver,remainder}_{abort,ok}`; gate: `periodic_transport_{abort,ok}` (interim) |
| [MCNX-GPU-06] | ownership-multibox (recorded per-step maximum excursion ≤ derived bound; regrid leg redistributes before next transport op) |
| [MCNX-GPU-07] | gate: inspection — no host per-particle loops, no AoS container in MCNuX; mech: anti-pattern needle in both technical specs |
| [MCNX-GPU-08] | gate: load-lifecycle check (table source + nonexistent/malformed table path aborts before evolution; valid paths read each baseline table exactly once per run via a load-count observable) |
| [MCNX-GPU-09] | selftest: residency parity (device-view coefficients inside a packet kernel bitwise equal to host pure-function evaluation at pinned in-range points); gate: inspection — runtime table consumers receive the range-enforced wrapper, no null-view evaluator reachable |
| [MCNX-GPU-10] | gate: guard-relaxation check (while any criterion is unmet, table-source + runtime-consumer combinations abort at startup with the documented reason; once relaxed, the same gate asserts a table-mode smoke run starts, steps, and produces finite coefficients) |
| [MCNX-GPU-11] | gate: clamp-reporting check (all-in-range table-mode run reports exactly zero on every axis counter; pinned out-of-range fixture reports the exact expected per-axis counts through the runtime channel) |
| [MCNX-CTX-01] | gate: build + inspection (grid access via `carpetx.hxx`/MultiFab/`Array4`/`indextype` only); validity-machinery run |
| [MCNX-CTX-02] | gate: configure without CarpetX fails on `REQUIRES CarpetX`; pinned ThornList builds clean |
| [MCNX-CTX-03] | ownership-multibox scheduling-mode counter: exactly one invocation per traversal of the routine's schedule bin (per `CCTK_EVOL` iteration for in-step routines), independent of the number of patches, levels and boxes, never per box or tile |
| [MCNX-CTX-04] | gate: poison/presync validity run + deliberately-under-declared meta-test fires |
| [MCNX-CTX-05] | cadence-lag (once-per-EVOL counter; one-step lag golden TSV) |
| [MCNX-CTX-06] | gate: paramcheck-abort check `subcycling_{yes,no}` (`use_subcycling = yes` aborts; `no` runs) |
| [MCNX-CTX-07] | gate: inspection (interpolator execution model absent from MCNuX); mech: anti-pattern needle in both technical specs |
| [MCNX-VER-01] | harness discovery gate: every benchmark is a discovered `<name>.par` + golden dir, `NPROCS 1`, 1e-12 defaults |
| [MCNX-VER-02] | gate: `TestMCNuX` ccl inspection (extension idiom, keyword values, hook-group scheduling); backgrounds exercised by schwarzschild-pt and the hydro benchmarks |
| [MCNX-VER-03] | schwarzschild-id (closed-form leg; golden fields); schwarzschild-pt |
| [MCNX-VER-04] | hydro-sphere-id (closed-form leg; golden fields); hydro-sphere-gather; stats-equilibration-explicit, stats-beam (profiles in use) |
| [MCNX-VER-05] | selftest: analytic-mode identity legs; stats-emission νx leg; stats-equilibration pair |
| [MCNX-VER-06] | harness run: at least the binding benchmark set exists and passes; every harness test committed under `MCNuX/test/` is listed in the [MCNX-VER-06] table or the [MCNX-VER-07] set with the ids it verifies; α-limit golden identity |
| [MCNX-VER-07] | statistical-reduction audit: every 4σ check appears as a z-score row with `\|z\| ≤ 4` in committed golden data |
| [MCNX-VER-08] | mech: requirement-id closure (ownership, declaration, coverage; phantom rows rejected) on every validator run |
| [MCNX-BLD-01] | gate: repository/arrangement layout audit; pinned ThornList compiles both thorns |
| [MCNX-BLD-02] | gate: configure-time dependency checks (`REQUIRES CarpetX`, `REQUIRES WeakLibInterp`); build without either fails |
| [MCNX-BLD-03] | selftest: `sizeof(amrex::Real) == 8` and `sizeof(amrex::ParticleReal) == 8`; gate: CPU and GPU configurations both build |
| [MCNX-BLD-04] | gate: the pinned test ThornList configures, builds, and runs the full harness suite clean |
| [MCNX-BLD-05] | harness discovery gate: every benchmark is discovered under `MCNuX/test/` and no harness test anywhere else; `TestMCNuX` ships no `test/` directory |
| [MCNX-BLD-06] | gate: production-parfile audit — `TestMCNuX` is in ActiveThorns only in `MCNuX/test/*.par` and the parameter files of the non-harness script gates (currently `agent_scripts/gate_paramcheck.sh`, with parameter files under `agent_scripts/gates/`); MCNuX builds and starts without `TestMCNuX` |

### Mechanical (validator)

`bash tools/validate_specs.sh` asserts this file carries the 7 mandated sections in
order; contains the `TestMCNuX` idiom literals `SHARES: ADMBaseX`,
`EXTENDS KEYWORD initial_data`, `SHARES: HydroBaseX`, and
`EXTENDS KEYWORD initial_hydro`, and the matrix identity phrase `the closure list`;
that its cited `flesh/` and `CarpetX/` paths resolve; and — the closure this file
exists to carry — that every `[MCNX-XXX-NN]` id declared in any coded spec appears in
the coverage matrix above, that every id in the matrix is declared by its owning spec
(no phantom rows), and that this file's own `[MCNX-VER-NN]` ids are declared in its
Correctness requirements section.

## Implementation freedom

- All `TestMCNuX` and `MCNuX` routine names, source layout, and languages; the
  self-test battery's internal organization and reporting format beyond "one named
  row per check with measured error and pass flag".
- `TestMCNuX` parameter names, defaults, and any additional analytic backgrounds or
  profile parameters — provided the pinned keyword values and formulas of
  [MCNX-VER-02]–[MCNX-VER-04] are among them.
- Benchmark grid extents, box placements, packet counts for the deterministic (non
  `stats-*`) runs, output cadences, and which variables beyond the pinned diagnostics
  are archived — once golden data is committed, these become pinned per benchmark by
  that data.
- Adding benchmarks and matrix rows beyond the binding set (the matrix grows by
  append; removing or weakening a pinned benchmark is a spec change). Each added
  harness test is listed in the [MCNX-VER-06] table or the [MCNX-VER-07] set with the
  ids it verifies, in the same change.
- How the non-harness gates are scripted (CI harness, shell, ctest) — their pass/fail
  criteria above are binding, their packaging is not.
- How the analysis routines compute σ (analytic propagation vs documented sample
  estimate) — the choice is documented per check and frozen by its golden data.

## Open questions / assumptions

- **Assumption: `EXTENDS KEYWORD` across repositories (recorded).** No thorn in the
  CarpetX checkout itself uses `EXTENDS KEYWORD`, but the flesh implements it
  (`flesh/lib/sbin/parameter_parser.pl`, range merging and the RESTRICTED-only rule in
  `flesh/lib/sbin/ImpParamConsistency.pl`), the extended keywords are RESTRICTED in
  the base thorns' param.ccl, and the stack's own parameter files reference externally
  extended values (`CarpetX/CarpetX/par/brill-lindquist-write.par` sets
  `ADMBaseX::initial_data = "Brill-Lindquist"`). This spec relies on that mechanism;
  if it regressed in the flesh, `TestMCNuX` would need a fallback (own keyword +
  `"none"` base values), which would be a spec change here.
- **Assumption (re-pin executed at golden capture): the `schwarzschild-pt` drift
  bound is a design bound; the legs are `Δt = M/4, M/8, M/16`.** The `1e-5`-relative
  bound (now at base `h = M/4`, `T = 100M`, `r ∈ [6M, 10M]`) is set from the expected
  error budget of an order-≥ 2 integrator on a trilinear-gathered analytic metric; the
  binding, resolution-independent requirements are the convergence order and the
  golden parity, and the resolution (never the order requirement) may be re-pinned
  with the measurement documented here. That re-pin has now happened, in the opposite
  direction from the one anticipated: with the face-aware substepped production push
  landing cell-face crossings exactly on faces, the measured drift at the original
  `M/16, M/32, M/64` legs sits at the double-precision accumulation floor
  (`~1e-15` over thousands of steps; base-leg drift `1e-14..3e-13`), so successive
  drift ratios are roundoff noise and the order-≥ 2 acceptance is unmeasurable there.
  The legs were re-pinned to `Δt = M/4, M/8, M/16` — same `T = 100M`, same fixed 32³
  grid on `[2, 130]³` (`dx = 4M`), same 8-packet fixture, keeping the original `M/16`
  leg as the finest — restoring the asymptotic regime: measured per-packet orders
  ≥ 2.88, max-norm orders 3.98/4.02, base-leg drift ≤ 6.9e-11 (the 1e-5 design bound
  holds with ~5 orders of margin). Measurement recorded in
  `.build/schwarzschild-pt/build.md` and the `MCNuX/test/schwarzschild-pt.par` header;
  the captured golden `mcnux_packet_diag` TSVs of
  `schwarzschild-pt`/`-dt2`/`-dt4` freeze these legs per Implementation freedom.
- **Assumption: statistical golden data is seed-frozen.** The z-score reduction of
  [MCNX-VER-07] deliberately freezes each statistical check at the primary seed; the
  secondary seed `20260730` exists for non-golden robustness cross-checks. A false
  4σ failure at the pinned seed is a fixed property discovered at golden-data
  creation and handled by the documented re-pin protocol of
  [rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md) — never by
  seed shopping.
- **Assumption: cell-centered sharp sphere surface.** The uniform-sphere profile's
  cell-center evaluation (no volume-fraction smoothing) makes the realized sphere
  resolution-dependent at the one-cell level; benchmarks that integrate over the
  sphere (beam attenuation path lengths) pin their grids so the surface cells are a
  ≤ 1% volume effect, absorbed into the expected-value computation of the analysis
  routine.
- **Open question: GPU-backend golden comparisons.** Golden data is generated
  single-rank CPU (the exact-reproducibility mode). GPU runs of the same benchmarks
  are compared through norm-based tolerances only (unordered atomics,
  [rng-and-statistical-acceptance](./rng-and-statistical-acceptance.md)
  [MCNX-RNG-08]); pinning concrete GPU-vs-golden norm tolerances requires measured
  reduction spreads and is deferred until the suite first runs on a GPU backend —
  recorded here so the gap is a decision, not an oversight.
