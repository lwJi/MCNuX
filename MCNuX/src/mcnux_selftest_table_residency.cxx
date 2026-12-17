// ---------------------------------------------------------------------------
// Rows 184..187 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — device residency of the baseline tables
// ([MCNX-GPU-09], [MCNX-OPA-01]) through mcnux_table_residency.hxx, on small
// synthetic tables that go through the same mapping and upload as the run's.
//
// On a CPU build a "device" pointer left on host memory would read the right
// numbers, so the host arrays are overwritten with NaN between the upload and
// every read. The production tables get the same parity check, over real
// packets, in agent_scripts/gate_paramcheck.sh.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_table_residency.hxx"

#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace MCNuX {

namespace {

// Every array gets its own phase, so that no two datasets are alike.
std::vector<double> synth_values(std::size_t count, std::size_t phase) {
  std::vector<double> values(count);
  for (std::size_t k = 0; k < count; ++k)
    values[k] = synth_tval(k + phase);
  return values;
}

std::array<wli::io::HostAxis, 3> thermo_axes(std::vector<double> rho,
                                             std::vector<double> T_K,
                                             std::vector<double> Ye) {
  std::array<wli::io::HostAxis, 3> axes;
  axes[0].name = "Density";
  axes[0].points = std::move(rho);
  axes[1].name = "Temperature";
  axes[1].points = std::move(T_K);
  axes[2].name = "Electron Fraction";
  axes[2].points = std::move(Ye);
  return axes;
}

// Three tables without a table_defect() that share no extent in any position
// where the mapping could confuse two, and whose axes all cover the parity
// points. The EOS variables are in none of the consumed orders, between
// unrelated ones, and the index datasets are 1-based as in the production file.
HostBaselineTables make_tables() {
  HostBaselineTables tables;

  wli::io::HostEmAbTable &emab = tables.emab;
  emab.nOpacities = 2;
  emab.nPoints = {4, 5, 6, 3};
  emab.speciesNames = {"Electron Neutrino", "Electron Antineutrino"};
  emab.common.energyGrid.points = {0.1, 2.7, 31.0, 300.0};
  emab.common.axes = thermo_axes(
      {1.0e6, 2.0e8, 3.0e10, 5.0e12, 1.0e15},
      {5.0e9, 1.3e10, 3.0e10, 8.0e10, 2.1e11, 7.0e11}, {0.02, 0.27, 0.61});
  emab.values = {synth_values(4 * 5 * 6 * 3, 0),
                 synth_values(4 * 5 * 6 * 3, 5)};
  emab.offset = {0.25, 0.125};

  wli::io::HostScatIsoTable &iso = tables.iso;
  iso.nOpacities = 2;
  iso.nMoments = 2;
  iso.nPoints = {5, 2, 6, 3, 4};
  iso.speciesNames = {"Electron Neutrino", "Electron Antineutrino"};
  iso.common.energyGrid.points = {0.2, 1.1, 8.0, 45.0, 250.0};
  iso.common.axes =
      thermo_axes({3.0e6, 4.0e8, 2.0e10, 6.0e11, 3.0e13, 8.0e14},
                  {6.0e9, 5.0e10, 6.0e11}, {0.01, 0.17, 0.33, 0.59});
  iso.values = {synth_values(5 * 2 * 6 * 3 * 4, 7),
                synth_values(5 * 2 * 6 * 3 * 4, 13)};
  iso.offset = {0.5, 0.375, 0.0625, 0.03125}; // species varies fastest

  wli::io::HostEosTable &eos = tables.eos;
  eos.nPoints = {7, 4, 5};
  eos.axes = thermo_axes({2.0e6, 1.0e8, 7.0e9, 2.0e11, 4.0e12, 6.0e13, 9.0e14},
                         {4.0e9, 2.2e10, 1.2e11, 6.5e11},
                         {0.03, 0.11, 0.29, 0.42, 0.6});
  for (const char *const name :
       {"Pressure", "Neutron Chemical Potential", "Electron Chemical Potential",
        "Entropy Per Baryon", "Proton Chemical Potential"}) {
    const int slot = int(eos.dv.size());
    wli::io::HostDV dv;
    dv.name = name;
    dv.values = synth_values(7 * 4 * 5, 17 + 6 * slot);
    dv.offset = 1.5 + 0.75 * slot;
    eos.dvByName.emplace(name, slot);
    eos.dv.push_back(std::move(dv));
  }
  eos.nVariables = int(eos.dv.size());
  eos.dvIndices.iPressure = 1;
  eos.dvIndices.iNeutronChemicalPotential = 2;
  eos.dvIndices.iElectronChemicalPotential = 3;
  eos.dvIndices.iEntropyPerBaryon = 4;
  eos.dvIndices.iProtonChemicalPotential = 5;

  return tables;
}

void poison(std::vector<double> &values) {
  std::fill(values.begin(), values.end(),
            std::numeric_limits<double>::quiet_NaN());
}

void poison(wli::io::HostOpacityCommon &common) {
  poison(common.energyGrid.points);
  for (auto &axis : common.axes)
    poison(axis.points);
}

// Everything the host views point at.
void poison(HostBaselineTables &tables, HostTableViews &host) {
  poison(tables.emab.common);
  poison(tables.iso.common);
  for (auto &values : tables.emab.values)
    poison(values);
  for (auto &values : tables.iso.values)
    poison(values);
  poison(tables.emab.offset);
  poison(tables.iso.offset);
  for (auto &axis : tables.eos.axes)
    poison(axis.points);
  for (auto &dv : tables.eos.dv)
    poison(dv.values);
  for (auto &axis : host.emab_log10_axes)
    poison(axis);
  for (auto &axis : host.iso_log10_axes)
    poison(axis);
}

// The device array of `count` elements holds exactly `want`.
bool holds(const double *device, int count, const std::vector<double> &want) {
  if (std::size_t(count) != want.size())
    return false;
  std::vector<double> got(want.size());
  amrex::Gpu::dtoh_memcpy(got.data(), device, got.size() * sizeof(double));
  return got == want;
}

std::vector<double> log10_of(std::vector<double> nodes) {
  for (double &node : nodes)
    node = std::log10(node);
  return nodes;
}

bool values_and_offsets_resident(const BaselineTableViews &v,
                                 const HostBaselineTables &want) {
  bool ok = holds(v.iso_offsets, 2 * v.iso_nMom, want.iso.offset);
  for (int s = 0; s < 2; ++s)
    ok = ok && v.emab_OS[s] == want.emab.offset[s] &&
         holds(v.emab_table[s], v.emab_nE * v.emab_nD * v.emab_nT * v.emab_nY,
               want.emab.values[s]) &&
         holds(v.iso_table[s],
               v.iso_nE * v.iso_nMom * v.iso_nD * v.iso_nT * v.iso_nY,
               want.iso.values[s]);
  const int mu_slots[3] = {2, 4, 1}; // of mu_e, mu_p, mu_n in make_tables()
  for (int m = 0; m < 3; ++m)
    ok = ok && v.eos_OS[m] == want.eos.dv[mu_slots[m]].offset &&
         holds(v.eos_table[m], v.eos_nD * v.eos_nT * v.eos_nY,
               want.eos.dv[mu_slots[m]].values);
  return ok;
}

bool axes_resident(const BaselineTableViews &v,
                   const HostBaselineTables &want) {
  const auto &emab = want.emab.common;
  const auto &iso = want.iso.common;
  const auto &eos = want.eos.axes;
  return holds(v.emab_LogEs, v.emab_nE, log10_of(emab.energyGrid.points)) &&
         holds(v.emab_LogDs, v.emab_nD, log10_of(emab.axes[0].points)) &&
         holds(v.emab_LogTs, v.emab_nT, log10_of(emab.axes[1].points)) &&
         holds(v.emab_Ys, v.emab_nY, emab.axes[2].points) &&
         holds(v.iso_LogEs, v.iso_nE, log10_of(iso.energyGrid.points)) &&
         holds(v.iso_LogDs, v.iso_nD, log10_of(iso.axes[0].points)) &&
         holds(v.iso_LogTs, v.iso_nT, log10_of(iso.axes[1].points)) &&
         holds(v.iso_Ys, v.iso_nY, iso.axes[2].points) &&
         holds(v.eos_Ds, v.eos_nD, eos[0].points) &&
         holds(v.eos_Ts_K, v.eos_nT, eos[1].points) &&
         holds(v.eos_Ys, v.eos_nY, eos[2].points);
}

bool is_finite(const ParityValues &v) {
  return std::isfinite(v.kappa_a) && std::isfinite(v.kappa_s) &&
         std::isfinite(v.eta) && std::isfinite(v.mu[0]) &&
         std::isfinite(v.mu[1]) && std::isfinite(v.mu[2]);
}

} // namespace

void append_table_residency_rows(Battery &b) {
  const HostBaselineTables pristine = make_tables();
  const bool well_formed = table_defect(pristine.eos).empty() &&
                           table_defect(pristine.emab).empty() &&
                           table_defect(pristine.iso).empty();

  HostBaselineTables tables = make_tables();
  HostTableViews host = host_table_views(tables);
  const ParityPoints points = parity_points();

  // Host references first, then upload, then destroy the host content.
  ParityValues function[num_parity_points], kernels[num_parity_points];
  const RangedTableCoefficients host_table{
      BaselineTableCoefficients{host.views}, nullptr};
  for (int i = 0; i < num_parity_points; ++i) {
    function[i] = parity_values(host_table, points.point[i]);
    kernels[i] = direct_kernel_values(tables, points.point[i]);
  }
  const ResidentBaselineTables resident(host.views);
  poison(tables, host);

  // Row 184 — table values and additive offsets arrive unchanged.
  b.add_boolean("tblres.values_offsets",
                well_formed &&
                    values_and_offsets_resident(resident.views(), pristine));

  // Row 185 — so do the axes, as log10 nodes where the kernels need those.
  b.add_boolean("tblres.axes", axes_resident(resident.views(), pristine));

  // Rows 186..187 — coefficients evaluated in a kernel on the resident views
  // equal, bitwise and for every species, the host evaluation of the same
  // function and the directly called WeakLibInterp kernels.
  const RangedTableCoefficients table{
      BaselineTableCoefficients{resident.views()}, nullptr};
  amrex::Gpu::DeviceVector<ParityValues> staging(num_parity_points);
  ParityValues *const out = staging.data();
  amrex::ParallelFor(num_parity_points, [=] AMREX_GPU_DEVICE(int i) noexcept {
    out[i] = parity_values(table, points.point[i]);
  });
  amrex::Gpu::streamSynchronize();
  std::vector<ParityValues> got(num_parity_points);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   got.begin());

  bool function_ok = true, kernels_ok = true;
  for (int i = 0; i < num_parity_points; ++i) {
    function_ok = function_ok && is_finite(function[i]) &&
                  same_coefficients(got[i], function[i]);
    kernels_ok = kernels_ok && is_finite(kernels[i]) &&
                 same_kernel_values(got[i], kernels[i]);
  }
  b.add_boolean("tblres.parity.pure_function", function_ok);
  b.add_boolean("tblres.parity.wli_kernels", kernels_ok);
}

} // namespace MCNuX
