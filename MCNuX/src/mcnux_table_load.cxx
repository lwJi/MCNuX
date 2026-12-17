// The once-per-run load of the baseline weaklib tables ([MCNX-GPU-08] of
// specs/particle-container-and-gpu.md), and the owner of the loaded content
// behind host_baseline_tables(). Once validated, the content is uploaded to
// the device ([MCNX-GPU-09], mcnux_table_residency.cxx) and released here.
//
// Scheduled at CCTK_PARAMCHECK: CarpetX traverses that bin exactly once, on a
// fresh start and on recovery alike, before any grid exists — so a bad table
// stops the run before evolution begins. (BASEGRID is re-traversed on every
// regrid, and INITIAL is skipped on recovery.)
//
// The readers are collective: only the I/O root opens a file, and every rank
// must make the same calls in the same order. No decision that could skip a
// reader call here may therefore depend on the rank.

#include "mcnux_table_load.hxx"

#include "mcnux_table_residency.hxx"

#include <AMReX_ParallelDescriptor.H>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <array>
#include <cstddef>
#include <exception>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace MCNuX {

namespace {

std::optional<HostBaselineTables> g_host_tables;

// Cumulative reader calls per table over the run; each must end at one.
struct LoadCounts {
  int eos = 0;
  int emab = 0;
  int iso = 0;
};
LoadCounts g_load_counts;

// Which table, and which parameter names its file.
struct TableSource {
  const char *table;
  const char *parameter;
  std::string path;
};

[[noreturn]] void fail_load(const TableSource &src, const std::string &reason) {
  CCTK_VERROR("MCNuX cannot load the %s table: %s (MCNuX::%s = \"%s\"). A run "
              "that uses the table coefficient source needs this table; there "
              "is no fallback to the analytic source or to zero coefficients "
              "([MCNX-GPU-08]).",
              src.table, reason.c_str(), src.parameter, src.path.c_str());
}

// The readers discard the cause of a failure, so tell the two common ones
// apart here. Only the I/O root may open the file; it broadcasts the answer, so
// that whichever rank aborts first reports the same reason. Collective: to be
// called only for the readers' own failure, which every rank sees.
std::string read_failure_reason(const std::string &path) {
  int readable = 0;
  if (amrex::ParallelDescriptor::IOProcessor())
    readable = std::ifstream(path) ? 1 : 0;
  amrex::ParallelDescriptor::Bcast(
      &readable, 1, amrex::ParallelDescriptor::IOProcessorNumber());
  return readable
             ? "file is not a structurally valid weaklib table of this kind"
             : "file is missing or unreadable";
}

struct LoadRecord {
  int count; // cumulative loads of this table
  int opens; // HDF5 files opened by this rank for this load
};

template <typename Table>
LoadRecord load_table(const TableSource &src,
                      Table (*const reader)(const std::string &), Table &table,
                      int &count) {
  if (src.path.empty())
    fail_load(src, "no path is set");

  const int opens_before = wli::io::hdf5_open_count();
  try {
    table = reader(src.path);
  } catch (const std::runtime_error &) {
    fail_load(src, read_failure_reason(src.path)); // thrown on every rank
  } catch (const std::exception &e) {
    fail_load(src, e.what()); // this rank only, e.g. out of memory
  }

  const std::string defect = table_defect(table);
  if (!defect.empty())
    fail_load(src, "structurally malformed: " + defect);

  return {++count, wli::io::hdf5_open_count() - opens_before};
}

template <std::size_t D>
std::string extents_string(const std::array<int, D> &n) {
  std::string out;
  for (const int extent : n)
    out += (out.empty() ? "" : "x") + std::to_string(extent);
  return out;
}

} // namespace

std::optional<HostBaselineTables> &host_baseline_tables() {
  return g_host_tables;
}

// The "MCNuX loaded ..." lines are the load-count observable that
// agent_scripts/gate_paramcheck.sh counts.
extern "C" void MCNuX_LoadTables(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_MCNuX_LoadTables;
  DECLARE_CCTK_PARAMETERS;

  HostBaselineTables &tables = g_host_tables.emplace();

  const TableSource eos_src{"EOS", "eos_table_path", eos_table_path};
  const LoadRecord eos = load_table(eos_src, wli::io::read_eos_table,
                                    tables.eos, g_load_counts.eos);
  CCTK_VINFO("MCNuX loaded EOS table: load count %d, file opens %d, extents "
             "(rho,T,Ye) %s, path %s",
             eos.count, eos.opens, extents_string(tables.eos.nPoints).c_str(),
             eos_src.path.c_str());
  // Consumers find these variables by name. The file's own index datasets are
  // only reported: they follow Fortran's 1-based convention in the production
  // file, and the reader passes them through unconverted.
  const auto &slots = tables.eos.dvByName;
  const auto &indices = tables.eos.dvIndices;
  CCTK_VINFO("MCNuX EOS chemical-potential slots (mu_e,mu_p,mu_n): by name "
             "(0-based) %d %d %d, file index datasets %d %d %d",
             slots.at(eos_mu_e_name), slots.at(eos_mu_p_name),
             slots.at(eos_mu_n_name), indices.iElectronChemicalPotential,
             indices.iProtonChemicalPotential,
             indices.iNeutronChemicalPotential);

  const TableSource emab_src{"EmAb", "emab_table_path", emab_table_path};
  const LoadRecord emab = load_table(emab_src, wli::io::read_emab_table,
                                     tables.emab, g_load_counts.emab);
  CCTK_VINFO("MCNuX loaded EmAb table: load count %d, file opens %d, species "
             "count %d, extents (E,rho,T,Ye) %s, path %s",
             emab.count, emab.opens, detail::num_species_loaded(tables.emab),
             extents_string(tables.emab.nPoints).c_str(),
             emab_src.path.c_str());

  const TableSource iso_src{"Iso", "iso_table_path", iso_table_path};
  const LoadRecord iso = load_table(iso_src, wli::io::read_scat_iso_table,
                                    tables.iso, g_load_counts.iso);
  CCTK_VINFO("MCNuX loaded Iso table: load count %d, file opens %d, species "
             "count %d, extents (E,moment,rho,T,Ye) %s, path %s",
             iso.count, iso.opens, detail::num_species_loaded(tables.iso),
             extents_string(tables.iso.nPoints).c_str(), iso_src.path.c_str());

  // The reader's energy nodes, for agent_scripts/gate_paramcheck.sh to compare
  // the emitted energies with: logged here so that the reference does not pass
  // through the resident copy that emission uses.
  if (test_emission) {
    const std::vector<double> &nodes = tables.emab.common.energyGrid.points;
    for (std::size_t i = 0; i < nodes.size(); ++i)
      CCTK_VINFO("MCNuX EmAb energy node %zu: %.17g MeV", i, nodes[i]);
  }

  {
    const HostTableViews host = host_table_views(tables);
    if (test_table_load && test_synthetic_packets)
      record_parity_references(tables, host.views);
    upload_baseline_tables(host);
  }
  g_host_tables.reset();
}

} // namespace MCNuX
