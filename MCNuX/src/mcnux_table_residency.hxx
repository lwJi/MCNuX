#ifndef MCNUX_TABLE_RESIDENCY_HXX
#define MCNUX_TABLE_RESIDENCY_HXX

// Device residency of the baseline weaklib tables ([MCNX-GPU-09] of
// specs/particle-container-and-gpu.md): from the loaded host bundle
// (mcnux_table_load.hxx) to a BaselineTableViews (mcnux_table_coeffs.hxx)
// whose every pointer may be dereferenced in a packet kernel.
//
//   host_table_views()       maps the reader's layout onto the view bundle;
//                            the only place that knows slots and extents
//   ResidentBaselineTables   copies what those views point at to the device
//   upload_baseline_tables() does so for the run, exactly once
//   resident_table_coefficients()  is what runtime consumers capture
//   resident_energy_nodes()  is the energy grid that emission bins on
//
// Storage spaces: table values, offsets, the Ye axes and the EOS axes (g/cm^3
// and Kelvin) are the reader's bytes. The readers deliver the opacity axes as
// physical nodes, but the opacity kernels interpolate on log10 nodes
// ([MCNX-OPA-03]); host_table_views() takes that one log10 per node of E, rho
// and T, and nothing else is derived. The EmAb energy nodes are resident in
// linear MeV as well: emission bins on them, and 10^log10(E) is not bitwise E.
//
// Free of cctk.h and CarpetX includes. Its compile-time checks are those of
// the two types it hands out, in mcnux_table_{coeffs,range}.hxx.

#include "mcnux_coefficients.hxx" // FluidState
#include "mcnux_table_coeffs.hxx"
#include "mcnux_table_load.hxx"
#include "mcnux_table_range.hxx"
#include "mcnux_units.hxx"

#include <wli_table.H>

#include <AMReX_GpuContainers.H>

#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>

namespace MCNuX {

// A view bundle on host memory. `views` points into log10_axes and into the
// HostBaselineTables it was made from, so it is valid while both live.
// Move-only: a copy would point into the original's axes.
struct HostTableViews {
  HostTableViews() = default;
  HostTableViews(HostTableViews &&) = default;
  HostTableViews &operator=(HostTableViews &&) = default;
  HostTableViews(const HostTableViews &) = delete;
  HostTableViews &operator=(const HostTableViews &) = delete;

  std::array<std::vector<double>, 3> emab_log10_axes; // E, rho, T
  std::array<std::vector<double>, 3> iso_log10_axes;  // E, rho, T
  BaselineTableViews views{};
  // The reader's EmAb energy nodes [MeV], views.emab_nE of them. Kept out of
  // BaselineTableViews, which only holds what the evaluator reads.
  const double *emab_Es_MeV = nullptr;
};

// The EmAb energy grid: strictly increasing nodes [MeV], for energy_bin() of
// mcnux_emission.hxx.
struct EnergyNodes {
  const double *E_MeV;
  int count;
};

// Aborts if an array's length differs from the extents it is viewed with.
HostTableViews host_table_views(const HostBaselineTables &tables);

// Owner of one device copy of everything a host view bundle points at.
class ResidentBaselineTables {
public:
  explicit ResidentBaselineTables(const HostTableViews &host);
  ResidentBaselineTables(const ResidentBaselineTables &) = delete;
  ResidentBaselineTables &operator=(const ResidentBaselineTables &) = delete;

  // Device pointers: never dereference them on the host.
  const BaselineTableViews &views() const noexcept { return views_; }
  EnergyNodes energy_nodes() const noexcept { return energy_nodes_; }

  // Number of doubles uploaded.
  std::size_t num_elements() const noexcept { return num_elements_; }

private:
  template <int D>
  void upload_values(wli::ResidentTable<D> &table, const std::array<int, D> &n,
                     const std::array<wli::AxisKind, D> &kind, double OS,
                     wli::Real const *&data);
  void upload_array(amrex::Gpu::DeviceVector<double> &array, int count,
                    wli::Real const *&data);

  BaselineTableViews views_;
  EnergyNodes energy_nodes_;
  std::size_t num_elements_ = 0;

  std::array<wli::ResidentTable<4>, num_tabulated_species> emab_;
  std::array<wli::ResidentTable<5>, num_tabulated_species> iso_;
  std::array<wli::ResidentTable<3>, num_chemical_potentials> eos_;
  std::array<amrex::Gpu::DeviceVector<double>, 4> emab_axes_; // E, rho, T, Ye
  std::array<amrex::Gpu::DeviceVector<double>, 4> iso_axes_;  // E, rho, T, Ye
  std::array<amrex::Gpu::DeviceVector<double>, 3> eos_axes_;  // rho, T, Ye
  amrex::Gpu::DeviceVector<double> iso_offsets_;
  amrex::Gpu::DeviceVector<double> emab_Es_MeV_;
};

// Upload the run's tables. They stay resident until AMReX shuts down; a second
// call aborts.
void upload_baseline_tables(const HostTableViews &host);

// The range-enforced evaluator on the resident tables, to be captured by value
// in packet kernels. Aborts if nothing is resident, so it never hands out null
// views. Clamps are counted in `counters`, which must be device memory that
// outlives the kernels; the caller folds it into the run tally once they are
// done (fold_clamp_counters() of mcnux_clamp.hxx, [MCNX-GPU-11]). nullptr
// counts nothing. There is no default, so that this is never an oversight.
RangedTableCoefficients resident_table_coefficients(ClampCounters *counters);

// The resident EmAb energy nodes, bitwise the file's. Device memory: never
// dereference it on the host. Aborts if nothing is resident.
EnergyNodes resident_energy_nodes();

// ---------------------------------------------------------------------------
// Residency parity: shared by the self-test rows (synthetic tables) and by
// MCNuX_TableResidencyCheck (the run's tables, inside packet kernels).
// ---------------------------------------------------------------------------

struct ParityPoint {
  Species species;
  double E_MeV;
  FluidState state;
};

// Every species at each of a few states, at nodes of no table axis. An
// aggregate, so that a kernel can capture it by value.
inline constexpr int num_parity_states = 6;
inline constexpr int num_parity_points = num_parity_states * NUM_SPECIES;
struct ParityPoints {
  ParityPoint point[num_parity_points];
};
ParityPoints parity_points();

struct ParityValues {
  double kappa_a, kappa_s, eta;
  double mu[num_chemical_potentials];
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE ParityValues parity_values(
    const RangedTableCoefficients &table, const ParityPoint &p) noexcept {
  const Coefficients c = table(p.species, p.E_MeV, p.state);
  return {c.kappa_a,
          c.kappa_s,
          c.eta,
          {table.base.chemical_potential(ChemicalPotential::Mu_e, p.state),
           table.base.chemical_potential(ChemicalPotential::Mu_p, p.state),
           table.base.chemical_potential(ChemicalPotential::Mu_n, p.state)}};
}

// The same quantities from the WeakLibInterp _Point kernels, called directly on
// the reader's arrays. Deliberately restates the layout instead of using
// host_table_views(), so that a mapping error there shows. The Iso kernel
// yields the moment Phi0; kappa_s is formed from it with elastic_opacity(), as
// in the function under test, so a wrong normalization does not show here.
// Leaves eta at zero: WeakLibInterp has no such quantity.
ParityValues direct_kernel_values(const HostBaselineTables &tables,
                                  const ParityPoint &p);

// Bitwise agreement with the pure function, and with the kernels (all but eta).
bool same_coefficients(const ParityValues &a, const ParityValues &b) noexcept;
bool same_kernel_values(const ParityValues &a, const ParityValues &b) noexcept;

static_assert(std::is_trivially_copyable<ParityPoints>::value &&
                  std::is_trivially_copyable<ParityValues>::value,
              "parity points and values must be trivially copyable (captured "
              "by value into, and staged out of, device kernels)");

// At startup, while the host tables exist: check the parity points, rho_min
// and the magnitude of kappa_s on them, and record the reference values that
// MCNuX_TableResidencyCheck compares against.
void record_parity_references(const HostBaselineTables &tables,
                              const BaselineTableViews &host);

} // namespace MCNuX

#endif // MCNUX_TABLE_RESIDENCY_HXX
