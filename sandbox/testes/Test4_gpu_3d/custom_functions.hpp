#ifndef CUSTOM_FUNCTIONS_3D_HPP
#define CUSTOM_FUNCTIONS_3D_HPP

#include "types.hpp"
#include <cmath>

// Forward declarations para manter custom_functions.hpp leve e sem dependências circulares
struct Simconfig;
template <LatticeType FluidLattice>
struct Grid3D;

namespace Custom {

    // ========================================================================
    // HOOK DE FORÇA CUSTOMIZADA (Chamado quando cfg.force_model == ForceModel::CUSTOM)
    // ========================================================================
    // Recebe:
    //   - (mx, my, mz): coordenadas EM MEMÓRIA (subtrair p.halo_x/y/z para físicas)
    //   - step:         passo temporal atual (permite forças dependentes do tempo, ex: binário em órbita)
    //   - rho:          densidade local
    //   - (jx, jy, jz): momento linear bruto sum(c_i * f_i) antes do shift de Guo
    //   - p:            SimParams (inclui cx_mem/cy_mem/cz_mem, g_mass, eps2, omega_z, custom_p[4])
    // Deve preencher:
    //   - (ux, uy, uz): velocidade física real (já com o shift de Guo +0.5*F/rho)
    //   - (fx, fy, fz): força volumétrica total que entra no termo fonte de Guo
    // ========================================================================
    LBM_INLINE void compute_custom_force(
        int mx, int my, int mz, int step,
        lbm_real rho, lbm_real jx, lbm_real jy, lbm_real jz,
        const SimParams& p,
        lbm_real& ux, lbm_real& uy, lbm_real& uz,
        lbm_real& fx, lbm_real& fy, lbm_real& fz) noexcept
    {
        (void)step;
        constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
        constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);

        // Exemplo default: Gravidade Newtoniana 3D + arrastamento tangencial no plano XY
        // controlado por p.custom_p[0] (rot_factor vindo do JSON)
        const lbm_real dx = static_cast<lbm_real>(mx) - p.cx_mem;
        const lbm_real dy = static_cast<lbm_real>(my) - p.cy_mem;
        const lbm_real dz = static_cast<lbm_real>(mz) - p.cz_mem;

        const lbm_real r2_soft = dx * dx + dy * dy + dz * dz + p.eps2;
        const lbm_real inv_r   = ONE / std::sqrt(r2_soft);
        const lbm_real inv_r3  = inv_r * inv_r * inv_r;

        const lbm_real f_rad = -rho * p.g_mass * inv_r3;
        const lbm_real f_rot =  rho * p.g_mass * p.custom_p[0] * inv_r3 * inv_r;

        // Vetor radial para fora: (dx, dy, dz) | Tangencial anti-horário em XY: (-dy, dx, 0)
        fx = f_rad * dx - f_rot * dy;
        fy = f_rad * dy + f_rot * dx;
        fz = f_rad * dz;

        const lbm_real inv_rho = ONE / rho;
        ux = (jx + HALF * fx) * inv_rho;
        uy = (jy + HALF * fy) * inv_rho;
        uz = (jz + HALF * fz) * inv_rho;
    }

    // ========================================================================
    // INICIALIZAÇÃO CUSTOMIZADA (Implementada em custom_functions.cpp)
    // Chamada pelo Initializer quando cfg.init_mode == InitMode::CUSTOM (ou ROTATING_TORUS)
    // ========================================================================
    template <LatticeType Lattice>
    void apply_custom_initialization(Grid3D<Lattice>& grid, const Simconfig& cfg);

} // namespace Custom

#endif // CUSTOM_FUNCTIONS_3D_HPP