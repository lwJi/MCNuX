// ---------------------------------------------------------------------------
// Rows 199..203 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the coefficient provenance of
// specs/neutrino-matter-interactions.md [MCNX-INT-05] (matrix row "event-side
// kappa equals coefficient-interface value bitwise" of
// specs/verification-suite-design.md) through episode_coefficients() of
// mcnux_advance.hxx, the function whose result EpisodeAdvance hands to its two
// interaction_time draws.
//
// At pinned (species, E, fluid-state) points the opacities it returns are
// compared, bitwise, with the coefficient interface (evaluate_coefficients of
// mcnux_coefficients.hxx) at the same point, converted to code units: as they
// are under the explicit scheme, and pushed through the [MCNX-TRP-02] map with
// the [MCNX-TRP-04] alpha under the relabeled one. Both sides are computed in
// one kernel, the execution space of the functor, and compared on the host.
// The last row pins the predicate behind episode-audit slot 14, which makes a
// non-finite table coefficient fatal (fold_episode_audit; the abort itself
// cannot run inside the battery).
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_advance.hxx"
#include "mcnux_coefficients.hxx"
#include "mcnux_interactions.hxx"
#include "mcnux_synth_tables.hxx"
#include "mcnux_table_residency.hxx"
#include "mcnux_trp.hxx"
#include "mcnux_units.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>
#include <vector>

namespace MCNuX {

namespace {

// One evaluation: what an episode of a packet of this species and fluid-frame
// energy would be handed in a cell of this state.
struct ProvenanceCase {
  Species species;
  double nu_code;
  FluidState state;
  TrpParams trp;
  double trp_dt_c;
};

struct ProvenanceSample {
  // episode_coefficients().
  double kappa_a, kappa_s;
  int flagged;
  // The coefficient interface at the same point, cm^-1 -> code.
  double kappa_a_if, kappa_s_if;
  int if_finite; // kappa_a, kappa_s and eta of the interface are all finite
  // The same pair as the selected scheme substitutes it, and the alpha used
  // (1 under the explicit scheme).
  double kappa_a_ref, kappa_s_ref, alpha;
};

static_assert(std::is_trivially_copyable<ProvenanceCase>::value &&
                  std::is_trivially_copyable<ProvenanceSample>::value,
              "cases and samples are copied to and from the device");

bool same_bits(double a, double b) noexcept {
  std::uint64_t ua, ub;
  std::memcpy(&ua, &a, sizeof ua);
  std::memcpy(&ub, &b, sizeof ub);
  return ua == ub;
}

// One device launch over the cases. `table` must be device-readable under the
// table source and is never invoked under the analytic one.
std::vector<ProvenanceSample>
evaluate_cases(const CoefficientSource src, const AnalyticOpacityParams &ap,
               const RangedTableCoefficients &table,
               const std::vector<ProvenanceCase> &cases) {
  const int count = int(cases.size());
  amrex::Gpu::DeviceVector<ProvenanceCase> cases_dev(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, cases.begin(), cases.end(),
                   cases_dev.begin());
  amrex::Gpu::DeviceVector<ProvenanceSample> staging(count);

  const ProvenanceCase *const in = cases_dev.data();
  ProvenanceSample *const out = staging.data();
  const AnalyticOpacityParams params = ap;
  const RangedTableCoefficients eval = table;
  amrex::ParallelFor(count, [=] AMREX_GPU_DEVICE(int i) noexcept {
    const ProvenanceCase &c = in[i];
    ProvenanceSample r{};

    const EpisodeCoefficients ec =
        episode_coefficients(src, params, eval, c.species, c.nu_code, c.state,
                             c.trp, c.trp_dt_c);
    r.kappa_a = ec.kappa_a_samp;
    r.kappa_s = ec.kappa_s_samp;
    r.flagged = ec.nonfinite ? 1 : 0;

    const Coefficients co =
        evaluate_coefficients(src, params, eval, c.species,
                              fluid_frame_energy_MeV(c.nu_code), c.state);
    r.if_finite = (std::isfinite(co.kappa_a) && std::isfinite(co.kappa_s) &&
                   std::isfinite(co.eta))
                      ? 1
                      : 0;
    r.kappa_a_if = opacity_cgs_to_code(co.kappa_a);
    r.kappa_s_if = opacity_cgs_to_code(co.kappa_s);

    r.kappa_a_ref = r.kappa_a_if;
    r.kappa_s_ref = r.kappa_s_if;
    r.alpha = 1.0;
    if (c.trp.relabeled) {
      r.alpha = effective_alpha(c.trp, r.kappa_a_if, c.trp_dt_c);
      const RelabeledCoefficients rc =
          relabel(0.0, r.kappa_a_if, r.kappa_s_if, r.alpha);
      r.kappa_a_ref = rc.kappa_a_p;
      r.kappa_s_ref = rc.kappa_s_p;
    }
    out[i] = r;
  });
  amrex::Gpu::streamSynchronize(); // before cases_dev and staging go away

  std::vector<ProvenanceSample> got(count);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());
  return got;
}

// A pinned point without its scheme.
struct ProvenancePoint {
  Species species;
  double E_MeV;
  FluidState state;
};

// Every point under every scheme setting. The fluid-frame energy is carried in
// code units, as in the functor; the lookup energy that both sides then form
// from it is the same double, whatever the rounding of this division.
std::vector<ProvenanceCase>
cases_of(const std::vector<ProvenancePoint> &points,
         const std::vector<ProvenanceCase> &schemes) {
  std::vector<ProvenanceCase> cases;
  for (const ProvenanceCase &scheme : schemes)
    for (const ProvenancePoint &p : points)
      cases.push_back({p.species, p.E_MeV / energy_code_to_MeV, p.state,
                       scheme.trp, scheme.trp_dt_c});
  return cases;
}

// The explicit scheme: as it is by default, and with the other two parameters
// set as a relabeled run would set them, which must not matter.
std::vector<ProvenanceCase> explicit_schemes() {
  ProvenanceCase plain{}, ignored{};
  plain.trp = TrpParams{false, 1.0, -1.0};
  plain.trp_dt_c = 1.0;
  ignored.trp = TrpParams{false, 0.75, 0.375};
  ignored.trp_dt_c = 1.0;
  return {plain, ignored};
}

// The relabeled scheme: the selection rule with a light-crossing time of one
// code unit (optically thick cells: its scaling branch), the rule with a
// crossing time so short that every cell is thin (alpha = 1), and the fixed
// override.
std::vector<ProvenanceCase> relabeled_schemes() {
  ProvenanceCase thick{}, thin{}, fixed{};
  thick.trp = TrpParams{true, 1.0, -1.0};
  thick.trp_dt_c = 1.0;
  thin.trp = TrpParams{true, 1.0, -1.0};
  thin.trp_dt_c = 0x1p-80;
  fixed.trp = TrpParams{true, 1.0, 0.375};
  fixed.trp_dt_c = 1.0;
  return {thick, thin, fixed};
}

// Bitwise parity of every sample with the interface: finite, not flagged, and
// the returned pair equal to the reference pair.
bool parity_holds(const std::vector<ProvenanceSample> &samples) {
  bool ok = !samples.empty();
  for (const ProvenanceSample &r : samples)
    ok = ok && r.if_finite == 1 && r.flagged == 0 &&
         std::isfinite(r.kappa_a_if) && std::isfinite(r.kappa_s_if) &&
         same_bits(r.kappa_a, r.kappa_a_ref) &&
         same_bits(r.kappa_s, r.kappa_s_ref);
  return ok;
}

// Explicit scheme: the returned pair IS the interface pair, and no alpha was
// applied.
bool explicit_holds(const std::vector<ProvenanceSample> &samples) {
  bool ok = parity_holds(samples);
  bool absorbing = false, scattering = false;
  for (const ProvenanceSample &r : samples) {
    ok = ok && r.alpha == 1.0 && same_bits(r.kappa_a, r.kappa_a_if) &&
         same_bits(r.kappa_s, r.kappa_s_if);
    absorbing = absorbing || r.kappa_a > 0.0;
    scattering = scattering || r.kappa_s > 0.0;
  }
  return ok && absorbing && scattering;
}

// Relabeled scheme: the returned pair is the primed pair. Both regimes must
// have occurred: alpha < 1, where an absorbing cell's pair really moved (the
// [MCNX-TRP-03] direction), from the rule and from the override; and
// alpha = 1, where the primed pair is the interface pair again.
bool relabeled_holds(const std::vector<ProvenanceSample> &samples,
                     const std::vector<ProvenanceCase> &cases) {
  bool ok = parity_holds(samples) && samples.size() == cases.size();
  int moved_rule = 0, moved_fixed = 0, identity = 0;
  for (std::size_t i = 0; ok && i < samples.size(); ++i) {
    const ProvenanceSample &r = samples[i];
    ok = ok && r.alpha > 0.0 && r.alpha <= 1.0;
    if (r.alpha == 1.0) {
      ok = ok && same_bits(r.kappa_a, r.kappa_a_if) &&
           same_bits(r.kappa_s, r.kappa_s_if);
      ++identity;
    } else if (r.kappa_a_if > 0.0) {
      ok = ok && r.kappa_a < r.kappa_a_if && r.kappa_s > r.kappa_s_if;
      ++(cases[i].trp.alpha_fixed > 0.0 ? moved_fixed : moved_rule);
    }
  }
  return ok && moved_rule > 0 && moved_fixed > 0 && identity > 0;
}

void poison(std::vector<double> &values) {
  for (double &v : values)
    v = std::numeric_limits<double>::quiet_NaN();
}

} // namespace

void append_provenance_rows(Battery &b) {
  const Species species[NUM_SPECIES] = {Species::NuE, Species::NuEBar,
                                        Species::NuX};

  // Analytic source: opacities distinct per species and per channel (exact
  // binary fractions), so that a mixed-up species or channel shows.
  const AnalyticOpacityParams ap = {
      {0.5, 0.25, 0.125}, {0.0625, 0.03125, 0.015625}, {1.0, 0.5, 1.0}};
  const FluidState states[] = {
      {1.0e10, 2.0, 0.25}, {3.0e12, 11.0, 0.375}, {5.0e14, 0.5, 0.1}};
  const double energies[] = {0.125, 3.7, 80.0};
  std::vector<ProvenancePoint> analytic_points;
  for (const Species s : species)
    for (const double E : energies)
      for (const FluidState &st : states)
        analytic_points.push_back({s, E, st});

  // Rows 199..200 — analytic source. Its table slot is the null-view evaluator
  // of the drivers, never invoked.
  {
    const std::vector<ProvenanceCase> cases =
        cases_of(analytic_points, explicit_schemes());
    const std::vector<ProvenanceSample> got = evaluate_cases(
        CoefficientSource::Analytic, ap, RangedTableCoefficients{}, cases);
    // The interface value is the species' parameter, converted once.
    bool ok = explicit_holds(got) && got.size() == cases.size();
    for (std::size_t i = 0; ok && i < got.size(); ++i) {
      const int is = species_index(cases[i].species);
      ok = same_bits(got[i].kappa_a, opacity_cgs_to_code(ap.kappa_a0[is])) &&
           same_bits(got[i].kappa_s, opacity_cgs_to_code(ap.kappa_s0[is]));
    }
    b.add_boolean("provenance.analytic.explicit", ok);
  }
  {
    const std::vector<ProvenanceCase> cases =
        cases_of(analytic_points, relabeled_schemes());
    b.add_boolean("provenance.analytic.relabeled",
                  relabeled_holds(
                      evaluate_cases(CoefficientSource::Analytic, ap,
                                     RangedTableCoefficients{}, cases),
                      cases));
  }

  // Table source: the synthetic tables at the residency parity points, every
  // species at each of six states, strictly inside every axis. No clamp
  // counters: nothing is counted here.
  const ParityPoints parity = parity_points();
  std::vector<ProvenancePoint> table_points;
  for (const ParityPoint &p : parity.point)
    table_points.push_back({p.species, p.E_MeV, p.state});

  const HostBaselineTables pristine_tables = synthetic_baseline_tables();
  const HostTableViews pristine_host = host_table_views(pristine_tables);
  const ResidentBaselineTables pristine(pristine_host);
  const RangedTableCoefficients table{
      BaselineTableCoefficients{pristine.views()}, nullptr};

  // Rows 201..202 — table source.
  const std::vector<ProvenanceCase> table_explicit =
      cases_of(table_points, explicit_schemes());
  const std::vector<ProvenanceSample> got_explicit =
      evaluate_cases(CoefficientSource::Table, ap, table, table_explicit);
  b.add_boolean("provenance.table.explicit", explicit_holds(got_explicit));
  {
    const std::vector<ProvenanceCase> cases =
        cases_of(table_points, relabeled_schemes());
    b.add_boolean("provenance.table.relabeled",
                  relabeled_holds(evaluate_cases(CoefficientSource::Table, ap,
                                                 table, cases),
                                  cases));
  }

  // Row 203 — the non-finite flag. Two defective copies of the tables, with
  // the axes intact so that the range policy still passes the point through:
  // NaN in the EmAb values (kappa_a and eta of the electron types; nu_x has no
  // EmAb opacity and stays finite) and NaN in the Iso values (kappa_s of every
  // species). Under either scheme the flag must be set exactly where the
  // interface value is not finite, and both outcomes must occur. The pristine
  // tables raise no flag (rows 201..202), and neither does the analytic
  // source with a defective table in its unused slot.
  HostBaselineTables emab_tables = synthetic_baseline_tables();
  for (auto &values : emab_tables.emab.values)
    poison(values);
  const HostTableViews emab_host = host_table_views(emab_tables);
  const ResidentBaselineTables emab_resident(emab_host);
  const RangedTableCoefficients emab_nan{
      BaselineTableCoefficients{emab_resident.views()}, nullptr};

  HostBaselineTables iso_tables = synthetic_baseline_tables();
  for (auto &values : iso_tables.iso.values)
    poison(values);
  const HostTableViews iso_host = host_table_views(iso_tables);
  const ResidentBaselineTables iso_resident(iso_host);
  const RangedTableCoefficients iso_nan{
      BaselineTableCoefficients{iso_resident.views()}, nullptr};

  std::vector<ProvenanceCase> schemes = explicit_schemes();
  for (const ProvenanceCase &scheme : relabeled_schemes())
    schemes.push_back(scheme);
  const std::vector<ProvenanceCase> flag_cases = cases_of(table_points, schemes);

  const std::vector<ProvenanceSample> got_emab =
      evaluate_cases(CoefficientSource::Table, ap, emab_nan, flag_cases);
  const std::vector<ProvenanceSample> got_iso =
      evaluate_cases(CoefficientSource::Table, ap, iso_nan, flag_cases);
  const std::vector<ProvenanceSample> got_unused =
      evaluate_cases(CoefficientSource::Analytic, ap, iso_nan, flag_cases);

  bool flag_ok = got_emab.size() == flag_cases.size() &&
                 got_iso.size() == flag_cases.size() &&
                 got_unused.size() == flag_cases.size();
  int emab_flagged = 0, emab_clear = 0, iso_flagged = 0;
  for (std::size_t i = 0; flag_ok && i < flag_cases.size(); ++i) {
    const bool electron_type = flag_cases[i].species != Species::NuX;
    // EmAb defect: the electron types' kappa_a is not finite; nu_x is clean.
    flag_ok = flag_ok && got_emab[i].flagged == (got_emab[i].if_finite ? 0 : 1) &&
              (got_emab[i].if_finite == 0) == electron_type &&
              std::isfinite(got_emab[i].kappa_a_if) == !electron_type;
    emab_flagged += got_emab[i].flagged;
    emab_clear += 1 - got_emab[i].flagged;
    // Iso defect: kappa_s is not finite for any species, kappa_a is.
    flag_ok = flag_ok && got_iso[i].flagged == 1 && got_iso[i].if_finite == 0 &&
              !std::isfinite(got_iso[i].kappa_s_if) &&
              std::isfinite(got_iso[i].kappa_a_if);
    iso_flagged += got_iso[i].flagged;
    // Analytic source: the table slot is never read.
    flag_ok = flag_ok && got_unused[i].flagged == 0 &&
              got_unused[i].if_finite == 1;
  }
  b.add_boolean("provenance.nonfinite_flag",
                flag_ok && emab_flagged > 0 && emab_clear > 0 &&
                    iso_flagged == int(flag_cases.size()));
}

} // namespace MCNuX
