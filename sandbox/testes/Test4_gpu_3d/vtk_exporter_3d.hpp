#ifndef VTK_EXPORTER_3D_HPP
#define VTK_EXPORTER_3D_HPP

#include "types.hpp"
#include "grid.hpp"
#include "config_init.hpp"

namespace VTKExporter3D {

    // Exporta os 3 cortes 2D ortogonais (planos XY, XZ, YZ centrados em center_x/y/z)
    // em formato .vti binário raw (< 2 MB por ficheiro — ideal para acompanhar a evolução)
    template <LatticeType Lattice>
    void export_slices(const Grid3D<Lattice>& grid, const Simconfig& cfg,
                       const SimParams& params, int step);

    // Exporta o volume 3D completo em formato .vti binário raw (cabeçalho UInt64 -> sem limite de 4 GB!)
    template <LatticeType Lattice>
    void export_volume_3d(const Grid3D<Lattice>& grid, const Simconfig& cfg,
                          const SimParams& params, int step);

} // namespace VTKExporter3D

#endif // VTK_EXPORTER_3D_HPP