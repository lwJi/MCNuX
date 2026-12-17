// The device-resident baseline tables of the run ([MCNX-GPU-09] of
// specs/particle-container-and-gpu.md), their owner, and the runtime parity
// check that packet kernels read them correctly. See the header for the layers.

#include "mcnux_table_residency.hxx"

#include "mcnux_clamp.hxx"  // fold_clamp_counters
#include "mcnux_gather.hxx" // for_each_packet_tile_raw

#include <AMReX.H> // ExecOnFinalize
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_ParallelDescriptor.H>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <optional>
#include <string>

namespace MCNuX {

// ---------------------------------------------------------------------------
// Host views
// ---------------------------------------------------------------------------

namespace {

// The reader's array, checked against the extents it is viewed with. (The
// readers and table_defect() check this too; a wrong length here would upload
// out-of-bounds memory.)
template <std::size_t D>
const double *viewed(const std::vector<double> &array,
                     const std::array<int, D> &n, const char *what) {
  if (array.size() != detail::num_elements(n))
    CCTK_VERROR("MCNuX table views: the %s array has %zu elements, but its "
                "extents need %zu ([MCNX-GPU-09])",
                what, array.size(), detail::num_elements(n));
  return array.data();
}

std::vector<double> log10_nodes(const std::vector<double> &nodes) {
  std::vector<double> logs(nodes.size());
  std::transform(nodes.begin(), nodes.end(), logs.begin(),
                 [](double node) { return std::log10(node); });
  return logs;
}

std::array<std::vector<double>, 3>
log10_axes(const wli::io::HostOpacityCommon &common) {
  return {log10_nodes(common.energyGrid.points),
          log10_nodes(common.axes[0].points),
          log10_nodes(common.axes[1].points)};
}

} // namespace

HostTableViews host_table_views(const HostBaselineTables &tables) {
  HostTableViews host;
  BaselineTableViews &v = host.views;

  const wli::io::HostEmAbTable &emab = tables.emab;
  host.emab_log10_axes = log10_axes(emab.common);
  v.emab_nE = emab.nPoints[0];
  v.emab_nD = emab.nPoints[1];
  v.emab_nT = emab.nPoints[2];
  v.emab_nY = emab.nPoints[3];
  host.emab_Es_MeV = viewed(emab.common.energyGrid.points,
                            std::array{v.emab_nE}, "EmAb linear E");
  v.emab_LogEs =
      viewed(host.emab_log10_axes[0], std::array{v.emab_nE}, "EmAb E");
  v.emab_LogDs =
      viewed(host.emab_log10_axes[1], std::array{v.emab_nD}, "EmAb rho");
  v.emab_LogTs =
      viewed(host.emab_log10_axes[2], std::array{v.emab_nT}, "EmAb T");
  v.emab_Ys =
      viewed(emab.common.axes[2].points, std::array{v.emab_nY}, "EmAb Ye");

  const wli::io::HostScatIsoTable &iso = tables.iso;
  host.iso_log10_axes = log10_axes(iso.common);
  v.iso_nE = iso.nPoints[0];
  v.iso_nMom = iso.nPoints[1];
  v.iso_nD = iso.nPoints[2];
  v.iso_nT = iso.nPoints[3];
  v.iso_nY = iso.nPoints[4];
  v.iso_LogEs = viewed(host.iso_log10_axes[0], std::array{v.iso_nE}, "Iso E");
  v.iso_LogDs = viewed(host.iso_log10_axes[1], std::array{v.iso_nD}, "Iso rho");
  v.iso_LogTs = viewed(host.iso_log10_axes[2], std::array{v.iso_nT}, "Iso T");
  v.iso_Ys = viewed(iso.common.axes[2].points, std::array{v.iso_nY}, "Iso Ye");
  v.iso_offsets = viewed(
      iso.offset, std::array{num_tabulated_species, v.iso_nMom}, "Iso offset");

  for (const Species s : {Species::NuE, Species::NuEBar}) {
    const int ea = emab_species_slot(s);
    v.emab_OS[ea] = emab.offset.at(ea);
    v.emab_table[ea] = viewed(emab.values.at(ea), emab.nPoints, "EmAb value");
    const int is = iso_species_slot(s);
    v.iso_table[is] = viewed(iso.values.at(is), iso.nPoints, "Iso value");
  }

  const wli::io::HostEosTable &eos = tables.eos;
  v.eos_nD = eos.nPoints[0];
  v.eos_nT = eos.nPoints[1];
  v.eos_nY = eos.nPoints[2];
  v.eos_Ds = viewed(eos.axes[0].points, std::array{v.eos_nD}, "EOS rho");
  v.eos_Ts_K = viewed(eos.axes[1].points, std::array{v.eos_nT}, "EOS T");
  v.eos_Ys = viewed(eos.axes[2].points, std::array{v.eos_nY}, "EOS Ye");
  // By name: the file's own index datasets are 1-based.
  const auto set_mu = [&](ChemicalPotential m, const char *name) {
    const wli::io::HostDV &dv = eos.dv.at(eos.dvByName.at(name));
    v.eos_OS[chemical_potential_index(m)] = dv.offset;
    v.eos_table[chemical_potential_index(m)] =
        viewed(dv.values, eos.nPoints, name);
  };
  set_mu(ChemicalPotential::Mu_e, eos_mu_e_name);
  set_mu(ChemicalPotential::Mu_p, eos_mu_p_name);
  set_mu(ChemicalPotential::Mu_n, eos_mu_n_name);

  return host;
}

// ---------------------------------------------------------------------------
// Device copy
// ---------------------------------------------------------------------------

// Both helpers read `data` as the host pointer and leave it as the device one.

template <int D>
void ResidentBaselineTables::upload_values(
    wli::ResidentTable<D> &table, const std::array<int, D> &n,
    const std::array<wli::AxisKind, D> &kind, double OS,
    wli::Real const *&data) {
  wli::TableMeta<D> meta;
  for (int d = 0; d < D; ++d) {
    meta.n[d] = n[d];
    meta.kind[d] = kind[d];
  }
  meta.OS = OS;
  const std::size_t count = std::size_t(meta.size());
  table.upload(meta, data, count);
  data = table.view().data;
  num_elements_ += count;
}

void ResidentBaselineTables::upload_array(
    amrex::Gpu::DeviceVector<double> &array, int count,
    wli::Real const *&data) {
  array.resize(count);
  amrex::Gpu::htod_memcpy(array.data(), data, count * sizeof(double));
  data = array.data();
  num_elements_ += std::size_t(count);
}

ResidentBaselineTables::ResidentBaselineTables(const HostTableViews &host)
    : views_(host.views), energy_nodes_{host.emab_Es_MeV, host.views.emab_nE} {
  constexpr auto Log = wli::AxisKind::Log;
  constexpr auto Linear = wli::AxisKind::Linear;
  constexpr auto NotInterp = wli::AxisKind::NotInterp;
  BaselineTableViews &v = views_;

  for (int s = 0; s < num_tabulated_species; ++s) {
    upload_values<4>(emab_[s], {v.emab_nE, v.emab_nD, v.emab_nT, v.emab_nY},
                     {Log, Log, Log, Linear}, v.emab_OS[s], v.emab_table[s]);
    // No single OS: the moments have their own, in iso_offsets.
    upload_values<5>(iso_[s],
                     {v.iso_nE, v.iso_nMom, v.iso_nD, v.iso_nT, v.iso_nY},
                     {Log, NotInterp, Log, Log, Linear}, 0.0, v.iso_table[s]);
  }
  for (int m = 0; m < num_chemical_potentials; ++m)
    upload_values<3>(eos_[m], {v.eos_nD, v.eos_nT, v.eos_nY},
                     {Log, Log, Linear}, v.eos_OS[m], v.eos_table[m]);

  upload_array(emab_axes_[0], v.emab_nE, v.emab_LogEs);
  upload_array(emab_axes_[1], v.emab_nD, v.emab_LogDs);
  upload_array(emab_axes_[2], v.emab_nT, v.emab_LogTs);
  upload_array(emab_axes_[3], v.emab_nY, v.emab_Ys);
  upload_array(iso_axes_[0], v.iso_nE, v.iso_LogEs);
  upload_array(iso_axes_[1], v.iso_nD, v.iso_LogDs);
  upload_array(iso_axes_[2], v.iso_nT, v.iso_LogTs);
  upload_array(iso_axes_[3], v.iso_nY, v.iso_Ys);
  upload_array(iso_offsets_, num_tabulated_species * v.iso_nMom, v.iso_offsets);
  upload_array(eos_axes_[0], v.eos_nD, v.eos_Ds);
  upload_array(eos_axes_[1], v.eos_nT, v.eos_Ts_K);
  upload_array(eos_axes_[2], v.eos_nY, v.eos_Ys);
  upload_array(emab_Es_MeV_, energy_nodes_.count, energy_nodes_.E_MeV);
}

// ---------------------------------------------------------------------------
// The run's resident tables
// ---------------------------------------------------------------------------

namespace {

std::optional<ResidentBaselineTables> g_resident;

int g_upload_count = 0; // cumulative over the run; must end at one

const ResidentBaselineTables &resident_tables() {
  if (!g_resident)
    CCTK_VERROR("MCNuX table coefficients were requested, but no baseline "
                "tables are resident on the device ([MCNX-GPU-09])");
  return *g_resident;
}

} // namespace

// The "MCNuX uploaded ..." line is the upload-count observable of
// agent_scripts/gate_paramcheck.sh.
void upload_baseline_tables(const HostTableViews &host) {
  if (g_resident)
    CCTK_VERROR(
        "MCNuX baseline tables are already resident on the device; they "
        "are uploaded once per run ([MCNX-GPU-09])");

  g_resident.emplace(host);
  ++g_upload_count;
  // The device memory must go before AMReX tears down its arenas. CarpetX does
  // that in the CCTK_SHUTDOWN bin, so a routine there could run too late.
  amrex::ExecOnFinalize([] { g_resident.reset(); });

  CCTK_VINFO("MCNuX uploaded baseline tables: upload count %d, %zu doubles "
             "resident",
             g_upload_count, g_resident->num_elements());
}

RangedTableCoefficients resident_table_coefficients(ClampCounters *counters) {
  return {BaselineTableCoefficients{resident_tables().views()}, counters};
}

EnergyNodes resident_energy_nodes() { return resident_tables().energy_nodes(); }

// ---------------------------------------------------------------------------
// Residency parity
// ---------------------------------------------------------------------------

ParityPoints parity_points() {
  // From the thin outer layers to the dense core. Cold or very dilute states
  // are avoided: there the electron-type opacities can vanish.
  constexpr struct {
    double E_MeV;
    FluidState state;
  } states[num_parity_states] = {
      {10.5, {3.3e11, 2.3, 0.31}},  {3.7, {1.7e8, 0.83, 0.47}},
      {25.3, {2.9e12, 6.1, 0.123}}, {61.7, {1.3e14, 17.3, 0.083}},
      {83.9, {4.7e13, 31.7, 0.21}}, {1.9, {7.1e9, 1.37, 0.38}},
  };
  ParityPoints points{};
  int n = 0;
  for (const auto &s : states)
    for (int i = 0; i < NUM_SPECIES; ++i)
      points.point[n++] = {static_cast<Species>(i), s.E_MeV, s.state};
  return points;
}

ParityValues direct_kernel_values(const HostBaselineTables &tables,
                                  const ParityPoint &p) {
  const double T_K = p.state.T_MeV * mev_to_kelvin;
  const double LogE = std::log10(p.E_MeV);
  const double LogD = std::log10(p.state.rho_cgs);
  const double LogT = std::log10(T_K);
  const double Ye = p.state.Ye;

  // The species' dataset by its on-disk name.
  const auto slot_of = [](const auto &t, const char *species) {
    return int(
        std::find(t.speciesNames.begin(), t.speciesNames.end(), species) -
        t.speciesNames.begin());
  };

  const auto kappa_a = [&](const char *species) {
    const wli::io::HostEmAbTable &t = tables.emab;
    const auto axes = log10_axes(t.common);
    const std::vector<double> &Ys = t.common.axes[2].points;
    const int s = slot_of(t, species);
    return wli::EmAbInterpolateSingleVariable4DPoint(
        LogE, LogD, LogT, Ye, axes[0].data(), int(axes[0].size()),
        axes[1].data(), int(axes[1].size()), axes[2].data(),
        int(axes[2].size()), Ys.data(), int(Ys.size()), t.offset.at(s),
        t.values.at(s).data());
  };

  const auto phi0 = [&](const char *species) { // not an opacity yet
    const wli::io::HostScatIsoTable &t = tables.iso;
    const auto axes = log10_axes(t.common);
    const std::vector<double> &Ys = t.common.axes[2].points;
    const int s = slot_of(t, species);
    const double OS =
        wli::IsoOffset(t.offset.data(), t.nOpacities, t.nMoments, s, 0);
    return wli::IsoInterpolateSingleVariable5DPoint(
        LogE, LogD, LogT, Ye, axes[0].data(), int(axes[0].size()),
        axes[1].data(), int(axes[1].size()), axes[2].data(),
        int(axes[2].size()), Ys.data(), int(Ys.size()), 0, t.nMoments, OS,
        t.values.at(s).data());
  };

  const auto mu = [&](const char *name) {
    const wli::io::HostEosTable &t = tables.eos;
    const auto dv =
        std::find_if(t.dv.begin(), t.dv.end(),
                     [&](const wli::io::HostDV &d) { return d.name == name; });
    if (dv == t.dv.end())
      CCTK_VERROR("the EOS table has no dataset \"%s\"", name);
    const std::vector<double> &Ds = t.axes[0].points;
    const std::vector<double> &Ts = t.axes[1].points;
    const std::vector<double> &Ys = t.axes[2].points;
    return wli::EosInterpolateSingleVariable3DPoint(
        p.state.rho_cgs, T_K, Ye, Ds.data(), int(Ds.size()), Ts.data(),
        int(Ts.size()), Ys.data(), int(Ys.size()), dv->offset,
        dv->values.data());
  };

  const char *const nue = "Electron Neutrino";
  const char *const nuebar = "Electron Antineutrino";
  ParityValues r{};
  if (p.species == Species::NuX) { // [MCNX-OPA-05]
    r.kappa_s = elastic_opacity(p.E_MeV, 0.5 * (phi0(nue) + phi0(nuebar)));
  } else {
    const char *const species = p.species == Species::NuE ? nue : nuebar;
    r.kappa_a = kappa_a(species);
    r.kappa_s = elastic_opacity(p.E_MeV, phi0(species));
  }
  r.mu[0] = mu("Electron Chemical Potential");
  r.mu[1] = mu("Proton Chemical Potential");
  r.mu[2] = mu("Neutron Chemical Potential");
  return r;
}

namespace {

bool same_bits(double a, double b) noexcept {
  return std::memcmp(&a, &b, sizeof a) == 0;
}

bool same_kappas(const ParityValues &a, const ParityValues &b) noexcept {
  return same_bits(a.kappa_a, b.kappa_a) && same_bits(a.kappa_s, b.kappa_s);
}

struct ParityReferences {
  ParityPoints points;
  ParityValues function[num_parity_points]; // RangedTableCoefficients on host
  ParityValues kernels[num_parity_points];  // WeakLibInterp called directly
};
std::optional<ParityReferences> g_parity; // numbers only, no table content

bool strictly_inside(double x, AxisBounds b) noexcept {
  return x > b.lo && x < b.hi;
}

// rho_min must be the highest of the three lowest density nodes ([MCNX-OPA-06]
// transparency floor). Machine tier: it passes through log10 and pow.
void check_rho_min(const HostBaselineTables &tables,
                   const BaselineTableViews &host) {
  const double emab = tables.emab.common.axes[0].points.front();
  const double iso = tables.iso.common.axes[0].points.front();
  const double eos = tables.eos.axes[0].points.front();
  const double rho_min = rho_min_cgs(host);
  CCTK_VINFO("MCNuX table rho_min = %.17g g/cm^3; lowest density nodes: EmAb "
             "%.17g, Iso %.17g, EOS %.17g (%s)",
             rho_min, emab, iso, eos,
             emab == iso && iso == eos ? "identical" : "they differ");
  if (!detail::approx_eq(rho_min, std::max({emab, iso, eos}),
                         detail::rtol_machine))
    CCTK_VERROR("MCNuX table rho_min = %.17g is not the highest of the "
                "tables' lowest density nodes ([MCNX-OPA-06])",
                rho_min);
}

// The magnitude of kappa_s against an estimate that uses no table. The parity
// checks cannot see a wrong normalization, because both sides apply the same
// one; the Iso dataset is a kernel moment although its Units string reads "Per
// Centimeter" ([MCNX-OPA-04]).
//
// Estimate: neutral-current elastic scattering off free, non-degenerate
// nucleons at rest, sum over N of n_N sigma_N with
//   sigma_N = G_F^2 E^2 / (pi (hbar c)^4) (C_V^2 + 3 C_A^2),
//   neutron: C_V = -1/2,                     C_A = -g_A/2,
//   proton:  C_V = 1/2 - 2 sin^2(theta_W),   C_A = +g_A/2,
// g_A = 1.26 and sin^2(theta_W) = 0.231. At E = 25 MeV that is sigma_n =
// 1.52e-41 and sigma_p = 1.26e-41 cm^2; at rho = 1e12 g/cm^3 and Ye = 0.25,
// n_n = 4.52e35 and n_p = 1.51e35 cm^-3. It is the same for all species.
//
// The factor 1.5 leaves room for nuclei, correlations and weak magnetism, but
// not for a factor 2 or a missing 4 pi E^2 (7.9e3). It cannot tell the total
// rate from the transport rate; self-test rows 90 and 196..197 pin that.
void check_elastic_magnitude(const RangedTableCoefficients &table) {
  constexpr double E_MeV = 25.0;
  constexpr FluidState state{1.0e12, 5.0, 0.25};
  constexpr double estimate = 8.75e-6; // cm^-1
  constexpr double window = 1.5;

  constexpr struct {
    Species species;
    const char *name;
  } all[] = {{Species::NuE, "nu_e"},
             {Species::NuEBar, "nu_e_bar"},
             {Species::NuX, "nu_x"}};
  for (const auto &s : all) {
    const double kappa_s = table(s.species, E_MeV, state).kappa_s;
    const double ratio = kappa_s / estimate;
    CCTK_VINFO("MCNuX table kappa_s(%s) = %.17g cm^-1 at 25 MeV, %.4f of the "
               "free-nucleon estimate",
               s.name, kappa_s, ratio);
    if (!(ratio >= 1.0 / window && ratio <= window)) // also catches NaN
      CCTK_VERROR("MCNuX table kappa_s(%s) = %.17g cm^-1 is not within a "
                  "factor %g of the free-nucleon estimate %g cm^-1 "
                  "([MCNX-OPA-04])",
                  s.name, kappa_s, window, estimate);
  }
  CCTK_VINFO("MCNuX table kappa_s magnitude: all species agree with the "
             "free-nucleon estimate");
}

} // namespace

bool same_coefficients(const ParityValues &a, const ParityValues &b) noexcept {
  return same_kappas(a, b) && same_bits(a.eta, b.eta);
}

bool same_kernel_values(const ParityValues &a, const ParityValues &b) noexcept {
  bool same = same_kappas(a, b);
  for (int m = 0; m < num_chemical_potentials; ++m)
    same = same && same_bits(a.mu[m], b.mu[m]);
  return same;
}

void record_parity_references(const HostBaselineTables &tables,
                              const BaselineTableViews &host) {
  check_rho_min(tables, host);

  const RangedTableCoefficients table{BaselineTableCoefficients{host}, nullptr};
  check_elastic_magnitude(table);

  ParityReferences &ref = g_parity.emplace();
  ref.points = parity_points();
  for (int i = 0; i < num_parity_points; ++i) {
    const ParityPoint &p = ref.points.point[i];
    if (!strictly_inside(p.E_MeV, energy_bounds_mev(host)) ||
        !strictly_inside(p.state.rho_cgs, density_bounds_cgs(host)) ||
        !strictly_inside(p.state.T_MeV, temperature_bounds_mev(host)) ||
        !strictly_inside(p.state.Ye, ye_bounds(host)))
      CCTK_VERROR("MCNuX table residency parity point %d is outside the "
                  "tables' range",
                  i);

    ref.function[i] = parity_values(table, p);
    ref.kernels[i] = direct_kernel_values(tables, p);
    // Comparing zeros or NaNs would prove nothing.
    const ParityValues &f = ref.function[i], &k = ref.kernels[i];
    bool usable = std::isfinite(f.kappa_a) && std::isfinite(f.kappa_s) &&
                  std::isfinite(f.eta) && std::isfinite(k.kappa_a) &&
                  std::isfinite(k.kappa_s);
    for (int m = 0; m < num_chemical_potentials; ++m)
      usable = usable && std::isfinite(k.mu[m]);
    if (p.species != Species::NuX)
      usable = usable && f.kappa_a > 0.0 && f.kappa_s > 0.0 &&
               k.kappa_a > 0.0 && k.kappa_s > 0.0;
    if (!usable)
      CCTK_VERROR("MCNuX table residency parity point %d has no usable "
                  "reference: kappa_a = %.17g, kappa_s = %.17g, eta = %.17g",
                  i, f.kappa_a, f.kappa_s, f.eta);
  }
}

// Evaluate every parity point in the kernel of every packet, and compare
// bitwise with the startup references. Any mismatch aborts the run, as does an
// empty population, which would check nothing.
extern "C" void MCNuX_TableResidencyCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_TableResidencyCheck;
  DECLARE_CCTK_PARAMETERS;

  if (!g_parity)
    CCTK_VERROR("MCNuX recorded no table residency parity references");
  const ParityReferences &ref = *g_parity;

  // The parity points are strictly in range, so this adds zero to the tally.
  amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
  const RangedTableCoefficients table =
      resident_table_coefficients(clamps.data());
  const ParityPoints points = ref.points;
  long packets = 0;
  long mismatches = 0; // (packet, point) pairs

  for_each_packet_tile_raw([&](const CarpetX::level_t, PacketContainer &,
                               const PacketIter &pti) {
    const long np = pti.numParticles();
    if (np == 0)
      return;

    amrex::Gpu::DeviceVector<ParityValues> staging(std::size_t(np) *
                                                   num_parity_points);
    ParityValues *const out = staging.data();
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(long ip) noexcept {
      for (int i = 0; i < num_parity_points; ++i)
        out[ip * num_parity_points + i] = parity_values(table, points.point[i]);
    });
    amrex::Gpu::streamSynchronize();

    std::vector<ParityValues> got(staging.size());
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                     got.begin());

    for (std::size_t n = 0; n < got.size(); ++n) {
      const int i = int(n % num_parity_points);
      const bool function_ok = same_coefficients(got[n], ref.function[i]);
      const bool kernels_ok = same_kernel_values(got[n], ref.kernels[i]);
      if (function_ok && kernels_ok)
        continue;
      if (mismatches++ == 0)
        CCTK_VWARN(CCTK_WARN_ALERT,
                   "MCNuX table residency parity: point %d differs from the "
                   "host pure function (%s) or the WeakLibInterp kernels (%s): "
                   "kappa_a = %.17g, kappa_s = %.17g, eta = %.17g, mu = %.17g "
                   "%.17g %.17g",
                   i, function_ok ? "no" : "yes", kernels_ok ? "no" : "yes",
                   got[n].kappa_a, got[n].kappa_s, got[n].eta, got[n].mu[0],
                   got[n].mu[1], got[n].mu[2]);
    }
    packets += np;
  });
  fold_clamp_counters(clamps); // every tile synchronized above

  amrex::ParallelDescriptor::ReduceLongSum(packets);
  amrex::ParallelDescriptor::ReduceLongSum(mismatches);
  if (packets == 0)
    CCTK_VERROR(
        "MCNuX table residency parity: no packets, nothing was checked");
  if (mismatches > 0)
    CCTK_VERROR("MCNuX table residency parity: %ld of %ld evaluations in "
                "packet kernels are not bitwise equal to the host references "
                "([MCNX-GPU-09], [MCNX-OPA-01])",
                mismatches, packets * num_parity_points);

  CCTK_VINFO("MCNuX table residency parity at iteration %d: %ld packets, %d "
             "points, 0 mismatches",
             int(cctk_iteration), packets, num_parity_points);
}

} // namespace MCNuX
