#ifndef MCNUX_GATHER_HXX
#define MCNUX_GATHER_HXX

// Shared driver-access plumbing for packet operators (the C1 factoring):
// the group-index lookups, the per-box gather constructors, the packet-tile
// walkers, and the per-packet diagnostic-table fill — hoisted verbatim from
// the anonymous namespace of mcnux_geodesic.cxx so the emission/creation
// loop (mcnux_emission.cxx) and later packet operators reuse ONE copy
// (never duplicated).
//
// Driver access follows the [MCNX-CTX-01] idiom: the grid hierarchy and the
// per-(patch, level, group) MultiFabs are reached through CarpetX's public
// API header <carpetx.hxx> (CarpetX::num_patches/num_levels/geometry/data);
// grid data is read only through amrex::Array4 views of groups declared in
// the calling routines' READS: clauses ([MCNX-CTX-04]), and written only
// through a CarpetX::write scope (SourceWriteScopes below).
//
// This header deliberately carries NO static_asserts: it is CarpetX-facing
// glue (the driver include below), not portable constexpr math. It is still
// #included from stub.cxx per the every-shared-header idiom so that it is
// compiled on every build.

#include <carpetx.hxx>

#include "mcnux_deposit.hxx"  // SourceGroups, SourceViews
#include "mcnux_excursion.hxx" // ExcursionBound, fold_excursion_guard
#include "mcnux_fluid.hxx"    // CellFluidGather
#include "mcnux_geodesic.hxx" // VertexMetricGather
#include "mcnux_particles.hxx"

#include <AMReX_Box.H>
#include <AMReX_Gpu.H>
#include <AMReX_ParIter.H>

#include <cctk.h>

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace MCNuX {

// ---------------------------------------------------------------------------
// Driver handles  (CarpetX public API, <carpetx.hxx>)
// ---------------------------------------------------------------------------
// Every CarpetX call below refuses with a CCTK_VERROR on a stale or
// out-of-range handle and outside the driver's SetupGH..Shutdown window, so
// no MCNuX-side null/extent guard is needed.

constexpr CarpetX::tl_t current_tl{0};

inline CarpetX::level_t level_handle(const int patch, const int level) {
  return CarpetX::level_t{CarpetX::patch_t{patch}, level};
}

// The current-time-level MultiFab of group `gi` on `level`, read-only.
inline const amrex::MultiFab &group_data(const CarpetX::level_t level,
                                         const int gi) {
  return CarpetX::data(CarpetX::group_t{level, CarpetX::gi_t{gi}}, current_tl);
}

// ---------------------------------------------------------------------------
// Group-index lookups
// ---------------------------------------------------------------------------

struct MetricGroups {
  int metric, lapse, shift;
};

inline MetricGroups metric_groups() {
  MetricGroups g{CCTK_GroupIndex("ADMBaseX::metric"),
                 CCTK_GroupIndex("ADMBaseX::lapse"),
                 CCTK_GroupIndex("ADMBaseX::shift")};
  if (g.metric < 0 || g.lapse < 0 || g.shift < 0)
    CCTK_VERROR("MCNuX needs the ADMBaseX metric, lapse, and shift groups "
                "(specs/geodesic-propagation.md, Source of truth); is "
                "ADMBaseX active?");
  return g;
}

// The four HydroBaseX groups of the fluid-state gather
// (specs/neutrino-matter-interactions.md [MCNX-INT-05]; vel is the only
// multi-member group). Mirrors metric_groups().
struct HydroGroups {
  int rho, vel, temperature, ye;
};

inline HydroGroups hydro_groups() {
  HydroGroups g{CCTK_GroupIndex("HydroBaseX::rho"),
                CCTK_GroupIndex("HydroBaseX::vel"),
                CCTK_GroupIndex("HydroBaseX::temperature"),
                CCTK_GroupIndex("HydroBaseX::Ye")};
  if (g.rho < 0 || g.vel < 0 || g.temperature < 0 || g.ye < 0)
    CCTK_VERROR("MCNuX fluid-state gather needs the HydroBaseX rho, vel, "
                "temperature, and Ye groups "
                "(specs/neutrino-matter-interactions.md [MCNX-INT-05]); is "
                "HydroBaseX active?");
  return g;
}

using PacketIter = amrex::ParIterSoA<PIdx::nattribs, IntIdx::nattribs>;

// ---------------------------------------------------------------------------
// Per-box gather constructors
// ---------------------------------------------------------------------------

// The gather functor for one grid box: the ADMBaseX views of the box
// (every group MultiFab of a level shares the level's BoxArray and
// DistributionMapping — the ones the packet container's ParGDB is built
// from, mcnux_geodesic.cxx — so a particle iterator's box index and a grid
// MFIter's box index both address the matching fab) plus the level geometry.
inline VertexMetricGather make_gather(const CarpetX::level_t level,
                                      const MetricGroups &groups,
                                      const int box) {
  VertexMetricGather gather{};
  gather.metric = group_data(level, groups.metric).const_array(box);
  gather.lapse = group_data(level, groups.lapse).const_array(box);
  gather.shift = group_data(level, groups.shift).const_array(box);
  const amrex::Geometry &geom = CarpetX::geometry(level);
  for (int d = 0; d < 3; ++d) {
    gather.prob_lo[d] = geom.ProbLo(d);
    gather.prob_hi[d] = geom.ProbHi(d);
    gather.dx[d] = geom.CellSize(d);
  }
  return gather;
}

inline VertexMetricGather make_gather(const CarpetX::level_t level,
                                      const MetricGroups &groups,
                                      const PacketIter &pti) {
  return make_gather(level, groups, pti.index());
}

// The fluid-gather functor for one grid box: the four HydroBaseX ccc views
// of the box plus the level geometry (same box-index reasoning as
// make_gather above).
inline CellFluidGather make_fluid_gather(const CarpetX::level_t level,
                                         const HydroGroups &groups,
                                         const int box) {
  CellFluidGather gather{};
  gather.rho = group_data(level, groups.rho).const_array(box);
  gather.vel = group_data(level, groups.vel).const_array(box);
  gather.temperature = group_data(level, groups.temperature).const_array(box);
  gather.ye = group_data(level, groups.ye).const_array(box);
  const amrex::Geometry &geom = CarpetX::geometry(level);
  for (int d = 0; d < 3; ++d) {
    gather.prob_lo[d] = geom.ProbLo(d);
    gather.dx[d] = geom.CellSize(d);
  }
  return gather;
}

inline CellFluidGather make_fluid_gather(const CarpetX::level_t level,
                                         const HydroGroups &groups,
                                         const PacketIter &pti) {
  return make_fluid_gather(level, groups, pti.index());
}

// ---------------------------------------------------------------------------
// Source-term write scopes
// ---------------------------------------------------------------------------

// The CarpetX::write scopes a self-walking (level-mode) depositor holds on
// MCNuX::rad_force and MCNuX::lepton_source for the duration of its walk:
// one pair per (patch, level), opened in the constructor and closed (RAII)
// when the object dies. The public API hands out a mutable MultiFab only
// through such a scope, and a scope cannot coexist with the scheduler's own
// (a WRITES: clause opens one) — so a routine holding this object declares
// READS: but no WRITES: on the two groups in schedule.ccl; the scope is its
// write declaration ([MCNX-CTX-04]).
//
// Deposits ACCUMULATE into the zeroed variables ([MCNX-HYD-03] zero-then-add),
// so each scope promises exactly the regions valid when it opens: CarpetX
// keeps promised data, leaves the validity bits unchanged, and scans the
// promised regions for poison/NaN when the scope closes.
//
// A packet stays in its box's tile until Redistribute(), so after crossing a
// box face it deposits into a ghost cell of that box. [MCNX-HYD-02] wants the
// deposit in the cell containing the event: call fold_ghosts() once, after the
// walk's last deposit, to add each ghost cell to the valid cell that owns it.
// The constructor zeroes the ghosts, so that they hold this walk's deposits
// only; otherwise a second depositor in the same step would add the first
// one's again. Only ghost copies are ever assigned, never an owning cell, so
// zero-then-add holds. The fold is within one level. A packet never deposits
// beyond the ghost width of its box: ExcursionGuard below stops it before the
// access and aborts the run ([MCNX-GPU-05] excursion bound).
class SourceWriteScopes {
public:
  SourceWriteScopes(const SourceGroups &groups, const char *const what) {
    const auto open = [&](const CarpetX::level_t level, const int gi) {
      const CarpetX::group_t group{level, CarpetX::gi_t{gi}};
      CarpetX::valid_t keep = CarpetX::make_valid_all();
      for (int vi = 0; vi < CarpetX::numvars(group); ++vi)
        keep &= CarpetX::valid(group, current_tl, CarpetX::vi_t{vi});
      CarpetX::write_t scope = CarpetX::write(group, current_tl, keep, what);
      scope.mfab().setBndry(0.0);
      return scope;
    };
    const int npatches = CarpetX::num_patches();
    patches_.resize(npatches);
    for (int patch = 0; patch < npatches; ++patch) {
      const int nlevels = CarpetX::num_levels(CarpetX::patch_t{patch});
      patches_[patch].reserve(nlevels);
      for (int lev = 0; lev < nlevels; ++lev) {
        const CarpetX::level_t level = level_handle(patch, lev);
        patches_[patch].push_back(Pair{open(level, groups.rad_force),
                                       open(level, groups.lepton_source)});
      }
    }
  }

  // The deposit views of one box of `level` (rad_force components 0..3,
  // lepton_source component 0).
  SourceViews views(const CarpetX::level_t level, const int box) {
    Pair &pair = patches_.at(level.patch().index()).at(level.index());
    amrex::MultiFab &rad = pair.rad_force.mfab();
    amrex::MultiFab &lep = pair.lepton_source.mfab();
    return SourceViews{rad.array(box, 0), rad.array(box, 1), rad.array(box, 2),
                       rad.array(box, 3), lep.array(box, 0)};
  }

  // Add the deposits in ghost cells to their owning cells, then refresh the
  // ghosts from the owners, as the scopes' validity promise requires. Ghosts
  // outside a non-periodic domain have no owner; no packet deposits there
  // ([MCNX-GPU-05]).
  void fold_ghosts() {
    amrex::Gpu::streamSynchronize();
    for (int patch = 0; patch < int(patches_.size()); ++patch) {
      for (int lev = 0; lev < int(patches_[patch].size()); ++lev) {
        const amrex::Periodicity period =
            CarpetX::geometry(level_handle(patch, lev)).periodicity();
        Pair &pair = patches_[patch][lev];
        for (amrex::MultiFab *const mf :
             {&pair.rad_force.mfab(), &pair.lepton_source.mfab()}) {
          mf->SumBoundary(0, mf->nComp(), mf->nGrowVect(), amrex::IntVect(0),
                          period);
          mf->FillBoundary(period);
        }
      }
    }
  }

private:
  struct Pair {
    CarpetX::write_t rad_force, lepton_source;
  };
  std::vector<std::vector<Pair> > patches_;
};

// ---------------------------------------------------------------------------
// Excursion guard  ([MCNX-GPU-05] excursion bound, mcnux_excursion.hxx)
// ---------------------------------------------------------------------------

// One mover's runtime side of the per-step packet motion bound: it builds the
// bound of each starting box, owns the step record the mover's kernels count
// violations into, and aborts the run from fold(). Every mover holds one per
// step — MCNuX_GeodesicPush, MCNuX_EpisodeDriver, and the remainder pass of
// MCNuX_Emission — and passes bound() and counts() to its advance functor
// (mcnux_advance.hxx). Always on; there is no parameter that disables it.
//
// The ghost width g_d is the smallest one ALLOCATED, as the driver reports it
// (CarpetX::nghostzones; never the ghost_size parameters), among the groups
// any mover gathers from or deposits into: the ADMBaseX metric, lapse and
// shift, the four HydroBaseX groups of the fluid gather, and the two MCNuX
// source-term groups. The same minimum serves every mover, also the push,
// which touches the metric only. The allowance is G_d = g_d - m_d with
// m_d = 0: the movers check every position they index at (the stage
// positions of the unpinned RK4 segment included, CheckedVertexGather), so no
// access reaches beyond the containing cell of a checked position.
class ExcursionGuard {
public:
  explicit ExcursionGuard(const char *const who)
      : who_(who), metric_(metric_groups()), hydro_(hydro_groups()),
        source_(source_groups()), counts_(excursion_num_slots, amrex::Long(0)) {
    G_.fill(std::numeric_limits<int>::max());
  }

  // The bound of the starting box `valid` (its valid cells, never a tile or a
  // grown box) on `level`.
  ExcursionBound bound(const CarpetX::level_t level, const amrex::Box &valid) {
    std::array<int, 3> g;
    g.fill(std::numeric_limits<int>::max());
    for (const int gi :
         {metric_.metric, metric_.lapse, metric_.shift, hydro_.rho, hydro_.vel,
          hydro_.temperature, hydro_.ye, source_.rad_force,
          source_.lepton_source}) {
      const std::array<int, 3> ng =
          CarpetX::nghostzones(CarpetX::group_t{level, CarpetX::gi_t{gi}});
      for (int d = 0; d < 3; ++d)
        g[d] = std::min(g[d], ng[d]);
    }
    ExcursionBound b{};
    for (int d = 0; d < 3; ++d) {
      b.lo[d] = valid.smallEnd(d);
      b.hi[d] = valid.bigEnd(d);
      b.G[d] = excursion_allowance(g[d], 0);
      G_[d] = std::min(G_[d], b.G[d]);
    }
    return b;
  }

  // The step record the kernels count into (excursion_num_slots slots).
  amrex::Long *counts() { return counts_.data(); }

  // Abort the run if any packet of this mover violated the bound in this
  // step. Call right after the mover's last kernel and before the ghost
  // fold, Redistribute() and every other fold, so that nothing consumes the
  // step's packets or source terms first.
  void fold() {
    amrex::Gpu::streamSynchronize();
    fold_excursion_guard(counts_, G_.data(), who_);
  }

private:
  const char *who_;
  MetricGroups metric_;
  HydroGroups hydro_;
  SourceGroups source_;
  amrex::Gpu::DeviceVector<amrex::Long> counts_;
  // The smallest allowance among the bounds built so far (the ghost widths
  // are per group, so every box reports the same one).
  std::array<int, 3> G_;
};

// ---------------------------------------------------------------------------
// Packet-tile walkers
// ---------------------------------------------------------------------------

// Walk every particle tile of the population, raw form:
// f(level, pc, pti), level a CarpetX::level_t — callers build the gathers
// they need.
template <class F> void for_each_packet_tile_raw(F &&f) {
  for (int patch = 0; patch < num_packet_patches(); ++patch) {
    PacketContainer &pc = packet_population(patch);
    const int nlevels = CarpetX::num_levels(CarpetX::patch_t{patch});
    for (int lev = 0; lev < nlevels && lev <= pc.finestLevel(); ++lev) {
      const CarpetX::level_t level = level_handle(patch, lev);
      for (PacketIter pti(pc, lev); pti.isValid(); ++pti)
        f(level, pc, pti);
    }
  }
}

// Walk every particle tile of the population: f(pc, level, pti, gather).
template <class F>
void for_each_packet_tile(const MetricGroups &groups, F &&f) {
  for_each_packet_tile_raw([&](const CarpetX::level_t level,
                               PacketContainer &pc, const PacketIter &pti) {
    f(pc, level.index(), pti, make_gather(level, groups, pti));
  });
}

// ---------------------------------------------------------------------------
// Per-packet diagnostic table  (MCNuX::mcnux_packet_diag)
// ---------------------------------------------------------------------------

// Size of a 1d DISTRIB=CONSTANT diagnostic array as declared in
// interface.ccl (mcnux_packet_diag, mcnux_fluid_diag).
inline int diag_array_size(const char *const group) {
  const int gi = CCTK_GroupIndex(group);
  if (gi < 0)
    CCTK_VERROR("%s is not a known group", group);
  const CCTK_INT *const *const sizes = CCTK_GroupSizesI(gi);
  if (!sizes || CCTK_GroupDimI(gi) != 1)
    CCTK_VERROR("%s must be a 1-dimensional grid array", group);
  return int(*sizes[0]);
}

inline int packet_diag_size() {
  return diag_array_size("MCNuX::mcnux_packet_diag");
}

struct PacketDiagColumns {
  CCTK_REAL *x, *y, *z, *px, *py, *pz, *pt;
};

// Fill the diagnostic table from the current population: row = packet
// id - 1, columns the position, the lower momentum, and the covariant
// energy p_t. Defined in mcnux_geodesic.cxx (the population owner); shared
// so the emission diagnostic (mcnux_emission.cxx) fills the same table.
void fill_packet_diag(const MetricGroups &groups, const PacketDiagColumns &cols,
                      int nrows);

} // namespace MCNuX

#endif // MCNUX_GATHER_HXX
