// Host side of the per-step packet motion bound (the excursion-bound clause
// of [MCNX-GPU-05], specs/particle-container-and-gpu.md; definitions in
// mcnux_excursion.hxx): the fold that turns a mover's step record into the
// fatal run abort. The three movers — the geodesic push (mcnux_geodesic.cxx),
// the episode driver (mcnux_interactions.cxx) and the creation-step remainder
// pass (mcnux_emission.cxx) — call it through ExcursionGuard::fold of
// mcnux_gather.hxx. The check is always on.

#include "mcnux_excursion.hxx"

#include <cctk.h>

namespace MCNuX {

void fold_excursion_guard(const amrex::Gpu::DeviceVector<amrex::Long> &counts,
                          const int G[3], const char *const who) {
  amrex::Long host[excursion_num_slots] = {};
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, counts.begin(), counts.end(),
                   host);
  constexpr char axis[excursion_num_slots] = {'x', 'y', 'z'};
  for (int d = 0; d < excursion_num_slots; ++d) {
    if (host[d] == 0)
      continue;
    // A violating packet is counted once, under the first direction in which
    // it failed; the first such direction is reported, with the others'
    // counts.
    CCTK_VERROR(
        "MCNuX %s: %ld packet(s) exceeded the per-step excursion bound G_%c = "
        "%d cell(s) beyond the starting box ([MCNX-GPU-05]): a gather or "
        "deposit for them would index outside the box's ghost region, or "
        "their end-of-step position lies there. Violating packets by first "
        "failing direction: x %ld, y %ld, z %ld. Nothing was clamped or "
        "removed. Reduce the time step, raise the driver's ghost width, or "
        "use larger boxes (the bound is relative to the packet's starting "
        "box)",
        who, long(host[d]), axis[d], G[d], long(host[0]), long(host[1]),
        long(host[2]));
  }
}

} // namespace MCNuX
