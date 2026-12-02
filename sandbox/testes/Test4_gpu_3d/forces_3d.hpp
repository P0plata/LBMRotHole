#ifndef FORCES_3D_HPP
#define FORCES_3D_HPP

#include "types.hpp"
#include "custom_functions.hpp"
#include <cmath>
#include <type_traits>

namespace LBM {

    // Inversa da raiz quadrada: rsqrtf/rsqrt em hardware na GPU (CUDA), 1/sqrt no CPU
    LBM_INLINE lbm_real lbm_rsqrt(lbm_real x) noexcept {
    #ifdef __CUDACC__
        if constexpr (std::is_same_v<lbm_real, float>) {
            return rsqrtf(x);
        } else {
            return rsqrt(x);
        }
    #else
        return static_cast<lbm_real>(1.0) / std::sqrt(x);
    #endif
    }

    // ========================================================================
    // FONTE ÚNICA DE VERDADE PARA VELOCIDADE MACROSCÓPICA + FORÇAS (GUO 2002)
    // Partilhada pelo Solver, pelos Diagnósticos CSV e pelo VTK Exporter 3D!
    // ========================================================================
    template <ForceModel FModel>
    LBM_INLINE void compute_velocity_and_force(
        int mx, int my, int mz, int step,
        lbm_real rho, lbm_real jx, lbm_real jy, lbm_real jz,
        const SimParams& p,
        lbm_real& ux, lbm_real& uy, lbm_real& uz,
        lbm_real& fx, lbm_real& fy, lbm_real& fz) noexcept
    {
        constexpr lbm_real ZERO = static_cast<lbm_real>(0.0);
        constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
        constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);
        constexpr lbm_real TWO  = static_cast<lbm_real>(2.0);

        if constexpr (FModel == ForceModel::NONE) {
            (void)mx; (void)my; (void)mz; (void)step; (void)p;
            const lbm_real inv_rho = ONE / rho;
            fx = ZERO; fy = ZERO; fz = ZERO;
            ux = jx * inv_rho;
            uy = jy * inv_rho;
            uz = jz * inv_rho;

        } else if constexpr (FModel == ForceModel::CONSTANT) {
            // Validação Poiseuille 3D: força volumétrica constante
            (void)mx; (void)my; (void)mz; (void)step;
            const lbm_real inv_rho = ONE / rho;
            fx = p.const_fx;
            fy = p.const_fy;
            fz = p.const_fz;
            ux = (jx + HALF * fx) * inv_rho;
            uy = (jy + HALF * fy) * inv_rho;
            uz = (jz + HALF * fz) * inv_rho;

        } else if constexpr (FModel == ForceModel::GRAVITY_BONDI) {
            // Gravidade Newtoniana 3D pura (Acreção de Bondi, sem rotação):
            // F_g = -rho * G*M / (r^2 + eps^2)^(3/2) * (dx, dy, dz)
            (void)step;
            const lbm_real inv_rho = ONE / rho;
            const lbm_real dx = static_cast<lbm_real>(mx) - p.cx_mem;
            const lbm_real dy = static_cast<lbm_real>(my) - p.cy_mem;
            const lbm_real dz = static_cast<lbm_real>(mz) - p.cz_mem;

            const lbm_real r2_soft = dx * dx + dy * dy + dz * dz + p.eps2;
            const lbm_real inv_r   = lbm_rsqrt(r2_soft);
            const lbm_real g_coeff = -rho * p.g_mass * (inv_r * inv_r * inv_r);

            fx = g_coeff * dx;
            fy = g_coeff * dy;
            fz = g_coeff * dz;

            ux = (jx + HALF * fx) * inv_rho;
            uy = (jy + HALF * fy) * inv_rho;
            uz = (jz + HALF * fz) * inv_rho;

        } else if constexpr (FModel == ForceModel::GRAVITY_ROTATING) {
            // Referencial em rotação em torno de Z (Omega = (0, 0, omega_z)):
            //   F_g    = -rho * G*M / r_soft^3 * (dx, dy, dz)
            //   F_cent = +rho * omega_z^2 * (dx, dy, 0)
            //   F_cor  = -2*rho * (Omega x u) = +2*rho*omega_z * (uy, -ux, 0)
            // Solução implícita exata 2x2 para o acoplamento de Guo com Coriolis (2ª ordem, zero iterações)
            (void)step;
            const lbm_real inv_rho = ONE / rho;
            const lbm_real dx = static_cast<lbm_real>(mx) - p.cx_mem;
            const lbm_real dy = static_cast<lbm_real>(my) - p.cy_mem;
            const lbm_real dz = static_cast<lbm_real>(mz) - p.cz_mem;

            const lbm_real r2_soft = dx * dx + dy * dy + dz * dz + p.eps2;
            const lbm_real inv_r   = lbm_rsqrt(r2_soft);
            const lbm_real g_coeff = -rho * p.g_mass * (inv_r * inv_r * inv_r);
            const lbm_real c_coeff =  rho * p.omega_z2;

            // 1. Gravidade + Força Centrífuga
            const lbm_real fg_c = g_coeff + c_coeff;
            fx = fg_c * dx;
            fy = fg_c * dy;
            fz = g_coeff * dz;

            // 2. Velocidade intermédia u* e inversão exata de Coriolis
            const lbm_real ux_star = (jx + HALF * fx) * inv_rho;
            const lbm_real uy_star = (jy + HALF * fy) * inv_rho;

            ux = (ux_star + p.omega_z * uy_star) * p.inv_1_om2;
            uy = (uy_star - p.omega_z * ux_star) * p.inv_1_om2;
            uz = (jz + HALF * fz) * inv_rho;

            // 3. Incorpora F_cor exata em (fx, fy) para o termo fonte S_i da colisão de Guo
            const lbm_real cor_coeff = TWO * rho * p.omega_z;
            fx +=  cor_coeff * uy;
            fy += -cor_coeff * ux;

        } else if constexpr (FModel == ForceModel::CUSTOM) {
            Custom::compute_custom_force(mx, my, mz, step, rho, jx, jy, jz, p, ux, uy, uz, fx, fy, fz);
        }
    }

} // namespace LBM

#endif // FORCES_3D_HPP