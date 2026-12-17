// The synthetic baseline tables and the kernel that evaluates probes on them;
// see the header.

#include "mcnux_synth_tables.hxx"

#include "mcnux_selftest.hxx" // synth_tval

#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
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

void poison(std::vector<double> &values) {
  std::fill(values.begin(), values.end(),
            std::numeric_limits<double>::quiet_NaN());
}

void poison(wli::io::HostOpacityCommon &common) {
  poison(common.energyGrid.points);
  for (auto &axis : common.axes)
    poison(axis.points);
}

} // namespace

HostBaselineTables synthetic_baseline_tables() {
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

void poison_host_content(HostBaselineTables &tables, HostTableViews &host) {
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

EvaluationSummary evaluate_probes(const RangedTableCoefficients &table,
                                  const ParityPoint *probes, int count,
                                  int repeats) {
  amrex::Gpu::DeviceVector<ParityPoint> points(count);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, probes, probes + count,
                   points.begin());
  amrex::Gpu::DeviceVector<EvaluationSummary> summary(1, EvaluationSummary{});

  const ParityPoint *const p = points.data();
  EvaluationSummary *const sum = summary.data();
  amrex::ParallelFor(amrex::Long(count) * repeats, [=] AMREX_GPU_DEVICE(
                                                       amrex::Long n) noexcept {
    const ParityPoint &q = p[n % count];
    const Coefficients c = table(q.species, q.E_MeV, q.state);
    if (!std::isfinite(c.kappa_a) || !std::isfinite(c.kappa_s) ||
        !std::isfinite(c.eta))
      amrex::HostDevice::Atomic::Add(&sum->nonfinite, amrex::Long(1));
    if (c.kappa_a != 0.0 || c.kappa_s != 0.0 || c.eta != 0.0)
      amrex::HostDevice::Atomic::Add(&sum->nonzero, amrex::Long(1));
  });
  amrex::Gpu::streamSynchronize(); // before points and summary go away

  EvaluationSummary host;
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, summary.begin(), summary.end(),
                   &host);
  return host;
}

} // namespace MCNuX
