#ifndef MCNUX_TABLE_LOAD_HXX
#define MCNUX_TABLE_LOAD_HXX

// Host side of the baseline weaklib table set ([MCNX-GPU-08] of
// specs/particle-container-and-gpu.md; species axis [MCNX-OPA-08] of
// specs/opacity-eos-evaluation.md): the bundle of the three loaded tables and
// one structural validator per table. The scheduled load and the bundle's
// owner live in mcnux_table_load.cxx; the device copy is the business of
// mcnux_table_residency.hxx.
//
// The WeakLibInterp readers check dataset presence, ranks and most lengths;
// they do not check the species count, the second species' dataset size, axis
// lengths, or axis contents. The validators add those. They deliberately do
// NOT pin the production extents (any resolution is a valid table) and do not
// compare grids across files (no spec requirement).

#include "mcnux_opacity.hxx" // num_tabulated_species, *_species_slot
#include "mcnux_units.hxx"   // Species

#include <wli_io_eos.H>
#include <wli_io_opacity.H>

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace MCNuX {

// The baseline table set. NES/Pair/Brem are not resident at baseline
// ([MCNX-GPU-08]) and have no member here.
struct HostBaselineTables {
  wli::io::HostEosTable eos;
  wli::io::HostEmAbTable emab;
  wli::io::HostScatIsoTable iso;
};

// The run's loaded host tables. Engaged only inside MCNuX_LoadTables, which
// releases them (about 0.9 GB per rank for the production set) once they are
// resident on the device; use resident_table_coefficients() of
// mcnux_table_residency.hxx at run time.
std::optional<HostBaselineTables> &host_baseline_tables();

// On-disk names of the EOS dependent variables the baseline assembly consumes.
inline constexpr const char *eos_mu_e_name = "Electron Chemical Potential";
inline constexpr const char *eos_mu_p_name = "Proton Chemical Potential";
inline constexpr const char *eos_mu_n_name = "Neutron Chemical Potential";

namespace detail {

// The helpers below return the reason for a rejection, or "" if acceptable.

// One interpolation axis: the extent its datasets assume, at least the two
// nodes an interpolation interval needs, finite and strictly increasing;
// positive as well where the assembly takes log10 of the nodes.
inline std::string axis_defect(const std::string &label,
                               const std::vector<double> &points, int extent,
                               bool positive) {
  if (extent < 2)
    return label + " axis has fewer than 2 nodes";
  if (points.size() != std::size_t(extent))
    return label + " axis length " + std::to_string(points.size()) +
           " does not match the dataset extent " + std::to_string(extent);
  for (std::size_t i = 0; i < points.size(); ++i) {
    if (!std::isfinite(points[i]))
      return label + " axis is not finite";
    if (positive && !(points[i] > 0.0))
      return label + " axis is not positive";
    if (i > 0 && !(points[i] > points[i - 1]))
      return label + " axis is not strictly increasing";
  }
  return {};
}

// The (rho, T, Ye) axes shared by all three files; n holds their extents.
inline std::string
thermo_axes_defect(const std::array<wli::io::HostAxis, 3> &axes,
                   const std::array<int, 3> &n) {
  for (int a = 0; a < 3; ++a) {
    const std::string want = wli::io::schema::kAxisNames[a];
    if (axes[a].name != want)
      return "thermodynamic axis " + std::to_string(a) + " is named \"" +
             axes[a].name + "\", expected \"" + want + "\"";
    const bool positive = a < 2; // rho and T; Ye is interpolated linearly
    std::string defect = axis_defect(want, axes[a].points, n[a], positive);
    if (!defect.empty())
      return defect;
  }
  return {};
}

inline std::string offsets_defect(const std::vector<double> &offsets,
                                  std::size_t count) {
  if (offsets.size() != count)
    return "offset count " + std::to_string(offsets.size()) +
           " does not match the expected " + std::to_string(count);
  for (const double offset : offsets)
    if (!std::isfinite(offset))
      return "offset is not finite";
  return {};
}

template <std::size_t D>
std::size_t num_elements(const std::array<int, D> &n) noexcept {
  std::size_t count = 1;
  for (const int extent : n)
    count *= extent > 0 ? std::size_t(extent) : 0;
  return count;
}

// Number of species for which the file supplied data.
template <typename Table> int num_species_loaded(const Table &t) noexcept {
  int count = 0;
  for (const auto &values : t.values)
    count += !values.empty();
  return count;
}

// The species axis ([MCNX-OPA-08]): exactly the tabulated species, in the
// slot order the assembly indexes with, each dataset fully sized.
template <typename Table>
std::string species_defect(const Table &t, int nue_slot, int nuebar_slot) {
  const std::string want = std::to_string(num_tabulated_species);
  if (t.nOpacities != num_tabulated_species)
    return "species count nOpacities = " + std::to_string(t.nOpacities) +
           ", expected " + want;
  if (num_species_loaded(t) != num_tabulated_species ||
      t.values.size() != std::size_t(num_tabulated_species) ||
      t.speciesNames.size() != std::size_t(num_tabulated_species))
    return "number of species datasets is not " + want;
  if (t.speciesNames[nue_slot] != "Electron Neutrino" ||
      t.speciesNames[nuebar_slot] != "Electron Antineutrino")
    return "species datasets are not in the order nu_e, nu_e_bar";
  for (std::size_t s = 0; s < t.values.size(); ++s)
    if (t.values[s].size() != num_elements(t.nPoints))
      return "dataset \"" + t.speciesNames[s] + "\" has " +
             std::to_string(t.values[s].size()) + " values, expected " +
             std::to_string(num_elements(t.nPoints));
  return {};
}

} // namespace detail

// Structural validators: the reason the table is unusable, or "" if valid.

inline std::string table_defect(const wli::io::HostEosTable &t) {
  std::string defect = detail::thermo_axes_defect(t.axes, t.nPoints);
  if (!defect.empty())
    return defect;
  for (const char *const name : {eos_mu_e_name, eos_mu_p_name, eos_mu_n_name}) {
    const std::string label = std::string("dataset \"") + name + "\"";
    const auto it = t.dvByName.find(name);
    if (it == t.dvByName.end() || it->second < 0 ||
        std::size_t(it->second) >= t.dv.size())
      return label + " is missing";
    const wli::io::HostDV &dv = t.dv[it->second];
    if (dv.values.size() != detail::num_elements(t.nPoints))
      return label + " has " + std::to_string(dv.values.size()) +
             " values, expected " +
             std::to_string(detail::num_elements(t.nPoints));
    if (!std::isfinite(dv.offset))
      return label + " offset is not finite";
  }
  return {};
}

inline std::string table_defect(const wli::io::HostEmAbTable &t) {
  const auto &n = t.nPoints; // (E, rho, T, Ye)
  std::string defect = detail::species_defect(
      t, emab_species_slot(Species::NuE), emab_species_slot(Species::NuEBar));
  if (defect.empty())
    defect =
        detail::axis_defect("Energy", t.common.energyGrid.points, n[0], true);
  if (defect.empty())
    defect = detail::thermo_axes_defect(t.common.axes, {n[1], n[2], n[3]});
  if (defect.empty())
    defect = detail::offsets_defect(t.offset, std::size_t(t.nOpacities));
  return defect;
}

inline std::string table_defect(const wli::io::HostScatIsoTable &t) {
  const auto &n = t.nPoints; // (E, moment, rho, T, Ye)
  if (t.nMoments < 1 || t.nMoments != n[1])
    return "moment count nMoments = " + std::to_string(t.nMoments) +
           " does not match the dataset extent " + std::to_string(n[1]);
  std::string defect = detail::species_defect(
      t, iso_species_slot(Species::NuE), iso_species_slot(Species::NuEBar));
  if (defect.empty())
    defect =
        detail::axis_defect("Energy", t.common.energyGrid.points, n[0], true);
  if (defect.empty())
    defect = detail::thermo_axes_defect(t.common.axes, {n[2], n[3], n[4]});
  if (defect.empty())
    defect = detail::offsets_defect(t.offset, std::size_t(t.nOpacities) *
                                                  std::size_t(t.nMoments));
  return defect;
}

} // namespace MCNuX

#endif // MCNUX_TABLE_LOAD_HXX
