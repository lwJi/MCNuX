// ---------------------------------------------------------------------------
// Rows 192..193 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the energy grid of table-mode emission ([MCNX-PKT-03],
// [MCNX-GPU-09], [MCNX-GPU-10]): the resident linear-MeV nodes, and what the
// count pass forms from them, on the synthetic tables of mcnux_synth_tables.hxx.
//
// Nodes rebuilt as 10^log10(E) would fail both rows: that round trip is not
// bitwise on the synthetic grid. The production tables get the same check, on
// the emitted packets, in agent_scripts/gate_paramcheck.sh.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_clamp.hxx"
#include "mcnux_emission.hxx"
#include "mcnux_synth_tables.hxx"
#include "mcnux_table_residency.hxx"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>

#include <cmath>
#include <cstddef>
#include <vector>

namespace MCNuX {

namespace {

struct BinSample {
  double center;
  double eta[NUM_SPECIES];
};

} // namespace

void append_table_emission_rows(Battery &b) {
  const HostBaselineTables pristine = synthetic_baseline_tables();
  const std::vector<double> &E = pristine.emab.common.energyGrid.points;

  HostBaselineTables tables = synthetic_baseline_tables();
  HostTableViews host = host_table_views(tables);
  const ResidentBaselineTables resident(host);
  poison_host_content(tables, host);
  const EnergyNodes nodes = resident.energy_nodes();

  // Row 192 — the linear nodes arrive unchanged.
  const bool same_count = std::size_t(nodes.count) == E.size();
  std::vector<double> got(std::size_t(nodes.count));
  amrex::Gpu::dtoh_memcpy(got.data(), nodes.E_MeV, got.size() * sizeof(double));
  b.add_boolean("tblemis.nodes", same_count && got == E);

  // Row 193 — the bins of the count pass, formed in a kernel.
  amrex::Gpu::DeviceVector<ClampCounters> clamps(1, ClampCounters{});
  const RangedTableCoefficients table{
      BaselineTableCoefficients{resident.views()}, clamps.data()};
  const FluidState state = parity_points().point[0].state;
  const int nbins = num_energy_bins(nodes.count);
  amrex::Gpu::DeviceVector<BinSample> staging(nbins);
  BinSample *const out = staging.data();
  amrex::ParallelFor(nbins, [=] AMREX_GPU_DEVICE(int i) noexcept {
    const double center =
        bin_center_energy(energy_bin(nodes.E_MeV, nodes.count, i));
    out[i].center = center;
    for (int s = 0; s < NUM_SPECIES; ++s)
      out[i].eta[s] = table(static_cast<Species>(s), center, state).eta;
  });
  amrex::Gpu::streamSynchronize();
  std::vector<BinSample> bins(staging.size());
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, staging.begin(), staging.end(),
                   bins.begin());

  bool centers_ok = same_count && bins.size() + 1 == E.size();
  bool nux_dark = true, finite = true, emits = false;
  for (std::size_t i = 0; i < bins.size(); ++i) {
    const double eta_e = bins[i].eta[species_index(Species::NuE)];
    const double eta_ebar = bins[i].eta[species_index(Species::NuEBar)];
    centers_ok = centers_ok && bins[i].center == 0.5 * (E[i] + E[i + 1]);
    nux_dark = nux_dark && bins[i].eta[species_index(Species::NuX)] == 0.0;
    finite = finite && std::isfinite(eta_e) && std::isfinite(eta_ebar);
    emits = emits || eta_e > 0.0 || eta_ebar > 0.0;
  }
  b.add_boolean("tblemis.bin_centers",
                centers_ok && nux_dark && finite && emits &&
                    same_clamp_counters(clamp_counters_on_host(clamps),
                                        ClampCounters{}));
}

} // namespace MCNuX
