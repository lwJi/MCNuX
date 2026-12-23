// ---------------------------------------------------------------------------
// Row 198 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the NaN case of the [MCNX-GPU-05] motion bound of
// specs/particle-container-and-gpu.md through the mcnux_excursion.hxx
// classifier.
//
// Every other case of the classifier is a static_assert in that header. This
// one cannot be: the device compilers do not constant-evaluate a NaN operand
// (amdclang++ rejects NaN-producing arithmetic, nvcc any comparison of a
// NaN), so it is evaluated at runtime here.
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_excursion.hxx"

#include <cmath>
#include <limits>

namespace MCNuX {

void append_excursion_rows(Battery &b) {
  // The fixture of detail::excursion_classes_hold(): valid cells
  // [8, 15] x [0, 7]^2 on the domain [-2, 2] x [-1, 1]^2, dx = 0.25, one ghost
  // cell.
  const ExcursionBound bound{{8, 0, 0}, {15, 7, 7}, {1, 1, 1}};
  const double lo[3] = {-2.0, -1.0, -1.0};
  const double hi[3] = {2.0, 1.0, 1.0};
  const double dx[3] = {0.25, 0.25, 0.25};
  const double nan = std::numeric_limits<double>::quiet_NaN();

  // Row 198 — a NaN fails the bound and is not outside the domain, so it is a
  // violation, reported in the direction that holds it: as a cell index in x,
  // as a cell index in z behind two directions that are within, and as a
  // position (the floor of a NaN is a NaN).
  const double cell_x[3] = {nan, 4.0, 4.0};
  const double cell_z[3] = {12.0, 4.0, nan};
  const double pos_y[3] = {1.0, nan, 0.0};
  const ExcursionCheck c_x = classify_cell(bound, cell_x, lo, hi, dx);
  const ExcursionCheck c_z = classify_cell(bound, cell_z, lo, hi, dx);
  const ExcursionCheck c_p = classify_position(bound, pos_y, lo, hi, dx);
  b.add_boolean("excursion.classify.nan_violation",
                std::isnan(excursion_cells(nan, 8, 15)) &&
                    c_x.outcome == Excursion::Violation && c_x.dir == 0 &&
                    c_z.outcome == Excursion::Violation && c_z.dir == 2 &&
                    c_p.outcome == Excursion::Violation && c_p.dir == 1);
}

} // namespace MCNuX
