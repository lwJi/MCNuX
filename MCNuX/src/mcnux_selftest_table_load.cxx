// ---------------------------------------------------------------------------
// Rows 174..183 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the structural table validators of
// mcnux_table_load.hxx ([MCNX-GPU-08], [MCNX-OPA-08]) on tiny synthetic host
// tables. The readers already reject most broken files, so the gate script
// cannot reach these rejections with the production tables; each defect is
// injected here, and a row passes only if it is rejected for its own reason.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_table_load.hxx"

#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace MCNuX {

namespace {

// Distinct extents, so that a mixed-up axis order cannot pass.
constexpr int nE = 2, nMom = 2, nRho = 3, nT = 4, nYe = 5;

std::vector<double> nodes(int n, double first) {
  std::vector<double> points(n);
  for (int i = 0; i < n; ++i)
    points[i] = first + i;
  return points;
}

std::array<wli::io::HostAxis, 3> thermo_axes() {
  std::array<wli::io::HostAxis, 3> axes;
  axes[0].name = "Density";
  axes[0].points = nodes(nRho, 1.0);
  axes[1].name = "Temperature";
  axes[1].points = nodes(nT, 1.0);
  axes[2].name = "Electron Fraction";
  axes[2].points = nodes(nYe, 0.0); // a zero Ye node is allowed
  return axes;
}

wli::io::HostEosTable make_eos() {
  wli::io::HostEosTable t;
  t.nPoints = {nRho, nT, nYe};
  t.axes = thermo_axes();
  for (const char *const name : {"Neutron Chemical Potential", "Pressure",
                                 "Electron Chemical Potential",
                                 "Proton Chemical Potential"}) {
    wli::io::HostDV dv;
    dv.name = name;
    dv.values.assign(nRho * nT * nYe, 0.5);
    t.dvByName.emplace(name, int(t.dv.size()));
    t.dv.push_back(std::move(dv));
  }
  t.nVariables = int(t.dv.size());
  return t;
}

// The members the two opacity tables share.
template <typename Table> void fill_species(Table &t, std::size_t count) {
  t.common.energyGrid.points = nodes(nE, 1.0);
  t.common.axes = thermo_axes();
  t.nOpacities = 2;
  t.speciesNames = {"Electron Neutrino", "Electron Antineutrino"};
  t.values.assign(2, std::vector<double>(count, 0.5));
}

wli::io::HostEmAbTable make_emab() {
  wli::io::HostEmAbTable t;
  t.nPoints = {nE, nRho, nT, nYe};
  fill_species(t, nE * nRho * nT * nYe);
  t.offset.assign(2, 0.0);
  return t;
}

wli::io::HostScatIsoTable make_iso() {
  wli::io::HostScatIsoTable t;
  t.nPoints = {nE, nMom, nRho, nT, nYe};
  t.nMoments = nMom;
  fill_species(t, nE * nMom * nRho * nT * nYe);
  t.offset.assign(2 * nMom, 0.0);
  return t;
}

template <typename Table, typename Break>
bool rejects(Table t, Break break_it, const char *reason) {
  break_it(t);
  return table_defect(t).find(reason) != std::string::npos;
}

// The same defect in both opacity tables.
template <typename Break>
bool opacities_reject(Break break_it, const char *reason) {
  return rejects(make_emab(), break_it, reason) &&
         rejects(make_iso(), break_it, reason);
}

} // namespace

void append_table_load_rows(Battery &b) {
  // Rows 174..176 — a well-formed table of any resolution is accepted.
  b.add_boolean("tblload.accept.eos", table_defect(make_eos()).empty());
  b.add_boolean("tblload.accept.emab", table_defect(make_emab()).empty());
  b.add_boolean("tblload.accept.iso", table_defect(make_iso()).empty());

  // Row 177 — nOpacities other than the two tabulated species.
  b.add_boolean("tblload.reject.species_count",
                opacities_reject([](auto &t) { t.nOpacities = 1; },
                                 "species count nOpacities = 1"));

  // Row 178 — the second species' dataset is short.
  b.add_boolean("tblload.reject.short_species",
                opacities_reject([](auto &t) { t.values[1].pop_back(); },
                                 "dataset \"Electron Antineutrino\" has"));

  // Row 179 — species in the wrong slots.
  b.add_boolean(
      "tblload.reject.species_order",
      opacities_reject(
          [](auto &t) { std::swap(t.speciesNames[0], t.speciesNames[1]); },
          "not in the order nu_e, nu_e_bar"));

  // Row 180 — a repeated node, on an energy and on a thermodynamic axis.
  b.add_boolean(
      "tblload.reject.nonmonotonic_axis",
      opacities_reject(
          [](auto &t) {
            t.common.energyGrid.points[1] = t.common.energyGrid.points[0];
          },
          "Energy axis is not strictly increasing") &&
          rejects(
              make_eos(),
              [](auto &t) { t.axes[1].points[2] = t.axes[1].points[1]; },
              "Temperature axis is not strictly increasing"));

  // Row 181 — each consumed chemical potential is required.
  bool missing_mu = true;
  for (const char *const name : {eos_mu_e_name, eos_mu_p_name, eos_mu_n_name})
    missing_mu =
        missing_mu &&
        rejects(
            make_eos(), [&](auto &t) { t.dvByName.erase(name); },
            (std::string("dataset \"") + name + "\" is missing").c_str());
  b.add_boolean("tblload.reject.missing_mu", missing_mu);

  // Row 182 — thermodynamic axes in an unexpected order.
  b.add_boolean("tblload.reject.axis_name",
                rejects(
                    make_eos(),
                    [](auto &t) { std::swap(t.axes[0], t.axes[1]); },
                    "thermodynamic axis 0 is named \"Temperature\""));

  // Row 183 — a non-finite additive offset.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  b.add_boolean(
      "tblload.reject.nonfinite_offset",
      opacities_reject([=](auto &t) { t.offset.back() = nan; },
                       "offset is not finite") &&
          rejects(
              make_eos(), [=](auto &t) { t.dv[0].offset = nan; },
              "offset is not finite"));
}

} // namespace MCNuX
