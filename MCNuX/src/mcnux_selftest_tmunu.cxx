// ---------------------------------------------------------------------------
// Rows 247..250 of the MCNuX unit self-test battery (index -> name table in
// mcnux_selftest.cxx) — the "Tmunu closed forms" of
// specs/hydro-coupling-source-terms.md [MCNX-HYD-06] through the pure
// estimator core of mcnux_tmunu.hxx: the one-packet cell value on Minkowski
// (row 247) and the 8-point cell-to-vertex average on a uniform field (248),
// a field linear in the coordinates (249) and in the vertex-total identity
// on a periodic block (250). In-memory host fixtures only: no grid, no
// driver, no TmunuBaseX.
//
// Index convention of the fixtures (theirs alone — mcnux_tmunu.hxx takes its
// eight cell values explicitly and decides nothing): vertex v averages the
// cells v - d, d in {0,1}^3, i.e. cell i sits between vertices i and i + 1,
// with cell centres at (i + 1/2) h and vertices at i h. This is an INFERENCE
// from the spec formula eT(v) += sum_d q(v - d)/8; it has not been checked
// against CarpetX's vertex/cell index relation, which the scheduled
// contributor must pin.
//
// All values are O(1): detail::approx_eq has a 1e-30 absolute floor that
// would pass anything at physical momentum scale, and a zero target makes a
// relative check vacuous. Inputs are built from loop indices and from
// `volatile` scale factors so the compiler cannot constant-fold them: the
// runtime path, including any FMA fusion under -ffp-contract=fast, is the
// one exercised (the header's static_asserts never exercise it). Booleans
// only: each row's own pass flag enforces its tier (exact, or 1e-14).
// ---------------------------------------------------------------------------

#include "mcnux_selftest.hxx"

#include "mcnux_tetrad.hxx"
#include "mcnux_tmunu.hxx"
#include "mcnux_units.hxx"

#include <cstddef>
#include <vector>

namespace MCNuX {

namespace {

// A small block of cell values with the fixture's index convention.
struct CellBlock {
  int nx, ny, nz;
  std::vector<double> v;

  CellBlock(int nx_, int ny_, int nz_)
      : nx(nx_), ny(ny_), nz(nz_),
        v(std::size_t(nx_) * std::size_t(ny_) * std::size_t(nz_), 0.0) {}

  double &at(int i, int j, int k) {
    return v[std::size_t(i) + std::size_t(nx) * (std::size_t(j) +
                                                 std::size_t(ny) *
                                                     std::size_t(k))];
  }
  double at(int i, int j, int k) const {
    return v[std::size_t(i) + std::size_t(nx) * (std::size_t(j) +
                                                 std::size_t(ny) *
                                                     std::size_t(k))];
  }
};

// The eight cells v - d, d in {0,1}^3, adjacent to vertex (vi, vj, vk); with
// `periodic` the cell indices wrap, otherwise the vertex must be interior
// (1 <= v <= n - 1 per direction).
void adjacent_cells(const CellBlock &q, int vi, int vj, int vk, bool periodic,
                    double out[8]) {
  for (int d = 0; d < 8; ++d) {
    int i = vi - (d & 1);
    int j = vj - ((d >> 1) & 1);
    int k = vk - ((d >> 2) & 1);
    if (periodic) {
      i = (i + q.nx) % q.nx;
      j = (j + q.ny) % q.ny;
      k = (k + q.nz) % q.nz;
    }
    out[d] = q.at(i, j, k);
  }
}

bool within_machine(double got, double want) {
  return selftest_rel_error(got, want) <= detail::rtol_machine;
}

} // namespace

void append_tmunu_rows(Battery &b) {
  // Runtime-only scale factor (exactly 1): defeats constant folding.
  volatile double one_v = 1.0;
  const double one = one_v;

  // Row 247 — one packet in one cell on Minkowski (alpha = sqrt(gamma) = 1,
  // beta = 0): the accumulated q_{mu nu} against the independently written
  // N p_mu p_nu / (sqrt(gamma) alpha p^t dV), p_mu = (-p^t, p_i), all ten
  // components at relative 1e-14. p^t is the null closure of p_i.
  {
    const double N = 3.7 * one;
    const double dV = 0.3 * one;
    const double alpha = one;
    const double sqrt_gamma = one;
    const double beta[3] = {0.0, 0.0, 0.0};
    const double p[3] = {0.6 * one, -1.1 * one, 0.45 * one};
    const InverseSpatialMetric flat{1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0};
    const double pt_up = p_t_closure(p[0], p[1], p[2], flat, alpha);

    StressEnergy q{};
    tmunu_accumulate(q, N, alpha, sqrt_gamma, beta, p, pt_up, dV);

    // Independent: explicit p_mu, the quotient written out per component.
    const double pl[4] = {-pt_up, p[0], p[1], p[2]};
    bool ok = pt_up > 0.0;
    for (int mu = 0; mu < 4; ++mu)
      for (int nu = 0; nu < 4; ++nu) {
        const double want =
            N * pl[mu] * pl[nu] / (sqrt_gamma * alpha * pt_up * dV);
        ok = ok && want != 0.0 &&
             within_machine(stress_energy_component(q, mu, nu), want);
      }
    // The single-shot form agrees with the accumulated one bit for bit
    // (0 + x is exact).
    const StressEnergy c =
        tmunu_packet_contribution(N, alpha, sqrt_gamma, beta, p, pt_up, dV);
    ok = ok && detail::stress_energy_equal(q, c);
    b.add_boolean("tmunu.q.one_packet", ok);
  }

  // Row 248 — a spatially uniform, non-dyadic q on a 4^3 cell block:
  // eT(v) == q exactly at every interior vertex, eT zero-initialised and
  // added to once. Scalar form on several values, then the ten-component
  // form with ten distinct values.
  {
    bool ok = true;
    const double values[4] = {0.1 * one, 0.7 * one, -1.0 / 3.0 * one,
                              2.9 * one};
    for (const double qv : values) {
      CellBlock q(4, 4, 4);
      for (double &x : q.v)
        x = qv;
      for (int vk = 1; vk < q.nz; ++vk)
        for (int vj = 1; vj < q.ny; ++vj)
          for (int vi = 1; vi < q.nx; ++vi) {
            double cells[8];
            adjacent_cells(q, vi, vj, vk, false, cells);
            double eT = 0.0;
            eT += cell_to_vertex_average(cells);
            ok = ok && eT == qv;
          }
    }

    StressEnergy u{};
    u.tt = 1.3 * one;
    u.tx = -0.1 * one;
    u.ty = 0.2 * one;
    u.tz = -0.3 * one;
    u.xx = 0.7 * one;
    u.xy = 0.11 * one;
    u.xz = -0.13 * one;
    u.yy = 0.9 * one;
    u.yz = 0.17 * one;
    u.zz = 1.1 * one;
    StressEnergy cells[8];
    for (StressEnergy &c : cells)
      c = u;
    StressEnergy eT{};
    stress_energy_add(eT, cell_to_vertex_average(cells));
    ok = ok && detail::stress_energy_equal(eT, u);
    b.add_boolean("tmunu.vertex.uniform", ok);
  }

  // Row 249 — q linear in the coordinates on a 4 x 5 x 3 cell block, cell
  // centres at (i + 1/2) h, vertices at i h. Dyadic coefficients and h:
  // the vertex value is reproduced with ==. Non-dyadic coefficients and h:
  // at relative 1e-14 (the field is strictly positive on the block, so the
  // relative tier is meaningful).
  {
    bool ok = true;
    struct Linear {
      double a, bx, by, bz, h;
      bool exact;
    };
    const Linear fields[2] = {
        {1.0 * one, 2.0 * one, -0.5 * one, 0.25 * one, 0.25 * one, true},
        {1.3 * one, 0.7 * one, 0.2 * one, 0.9 * one, 0.3 * one, false}};
    for (const Linear &f : fields) {
      const auto value = [&f](double x, double y, double z) {
        return f.a + f.bx * x + f.by * y + f.bz * z;
      };
      CellBlock q(4, 5, 3);
      for (int k = 0; k < q.nz; ++k)
        for (int j = 0; j < q.ny; ++j)
          for (int i = 0; i < q.nx; ++i)
            q.at(i, j, k) = value((double(i) + 0.5) * f.h,
                                  (double(j) + 0.5) * f.h,
                                  (double(k) + 0.5) * f.h);
      for (int vk = 1; vk < q.nz; ++vk)
        for (int vj = 1; vj < q.ny; ++vj)
          for (int vi = 1; vi < q.nx; ++vi) {
            double cells[8];
            adjacent_cells(q, vi, vj, vk, false, cells);
            double eT = 0.0;
            eT += cell_to_vertex_average(cells);
            const double want =
                value(double(vi) * f.h, double(vj) * f.h, double(vk) * f.h);
            ok = ok && want > 0.0 &&
                 (f.exact ? eT == want : within_machine(eT, want));
          }
    }
    b.add_boolean("tmunu.vertex.linear", ok);
  }

  // Row 250 — the vertex-total identity on a periodic 4 x 3 x 5 block
  // (modular cell indexing; one vertex per cell): sum over vertices of the
  // 8-point average = sum over cells of q at relative 1e-14, for a
  // non-uniform, strictly positive q (each cell contributes 1/8 to each of
  // its 8 vertices; positive sums, so no cancellation).
  {
    CellBlock q(4, 3, 5);
    double sum_cells = 0.0;
    for (int k = 0; k < q.nz; ++k)
      for (int j = 0; j < q.ny; ++j)
        for (int i = 0; i < q.nx; ++i) {
          const double x = one * (1.0 + 0.37 * double(i) +
                                  0.11 * double(j * j) +
                                  0.05 * double(k * i) +
                                  0.023 * double((i + 2 * j + 3 * k) % 7));
          q.at(i, j, k) = x;
          sum_cells += x;
        }
    double sum_vertices = 0.0;
    bool nonuniform = false;
    for (int vk = 0; vk < q.nz; ++vk)
      for (int vj = 0; vj < q.ny; ++vj)
        for (int vi = 0; vi < q.nx; ++vi) {
          double cells[8];
          adjacent_cells(q, vi, vj, vk, true, cells);
          const double avg = cell_to_vertex_average(cells);
          nonuniform = nonuniform || avg != q.at(vi, vj, vk);
          sum_vertices += avg;
        }
    b.add_boolean("tmunu.vertex.total_identity",
                  nonuniform && sum_cells > 0.0 &&
                      within_machine(sum_vertices, sum_cells));
  }
}

} // namespace MCNuX
