#include "solver_3d_impl.hpp"

namespace Solver3D {

// ============================================================================
// ESPECIALIZAÇÃO MRT PARA D3Q19 (d'Humières et al., 2002 + Forças de Guo 2002)
// Otimizada por pares s[0..8] = fp + fn (pares) e d[0..8] = fp - fn (ímpares)
// ============================================================================
template <>
struct Collider<D3Q19, CollisionType::MRT> {
    static constexpr bool SUPPORTED = true;

    template <bool UseForces>
    static LBM_INLINE void collide(
        lbm_real& f0,
        lbm_real fp[D3Q19::NUM_PAIRS], lbm_real fn[D3Q19::NUM_PAIRS],
        const lbm_real s[D3Q19::NUM_PAIRS], const lbm_real d[D3Q19::NUM_PAIRS],
        lbm_real rho, lbm_real ux, lbm_real uy, lbm_real uz,
        lbm_real fx, lbm_real fy, lbm_real fz,
        const SimParams& p) noexcept
    {
        constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
        constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);
        constexpr lbm_real TWO  = static_cast<lbm_real>(2.0);
        const lbm_real* __restrict__ s_mrt = p.s_mrt;

        // 1. Sub-somas de pares
        const lbm_real s_faces = s[0] + s[1] + s[2];
        const lbm_real s_xy    = s[3] + s[4];
        const lbm_real s_xz    = s[5] + s[6];
        const lbm_real s_yz    = s[7] + s[8];
        const lbm_real s_edges = s_xy + s_xz + s_yz;

        const lbm_real d_xy_p = d[3] + d[4];
        const lbm_real d_xy_m = d[3] - d[4];
        const lbm_real d_xz_p = d[5] + d[6];
        const lbm_real d_xz_m = d[5] - d[6];
        const lbm_real d_yz_p = d[7] + d[8];
        const lbm_real d_yz_m = d[7] - d[8];

        // 2. Os 15 momentos não-conservados atuais (m = M * f)
        const lbm_real s_xx_f = TWO * s[0] - s[1] - s[2];
        const lbm_real s_xx_e = s_xy + s_xz - TWO * s_yz;
        const lbm_real s_ww_f = s[1] - s[2];
        const lbm_real s_ww_e = s_xy - s_xz;

        const lbm_real m1  = static_cast<lbm_real>(-30.0) * f0 - static_cast<lbm_real>(11.0) * s_faces + static_cast<lbm_real>(8.0) * s_edges;
        const lbm_real m2  = static_cast<lbm_real>(12.0)  * f0 - static_cast<lbm_real>(4.0)  * s_faces + s_edges;
        const lbm_real m4  = static_cast<lbm_real>(-4.0)  * d[0] + d_xy_p + d_xz_p;
        const lbm_real m6  = static_cast<lbm_real>(-4.0)  * d[1] + d_xy_m + d_yz_p;
        const lbm_real m8  = static_cast<lbm_real>(-4.0)  * d[2] + d_xz_m + d_yz_m;
        const lbm_real m9  = s_xx_f + s_xx_e;
        const lbm_real m10 = -TWO * s_xx_f + s_xx_e;
        const lbm_real m11 = s_ww_f + s_ww_e;
        const lbm_real m12 = -TWO * s_ww_f + s_ww_e;
        const lbm_real m13 = s[3] - s[4];
        const lbm_real m14 = s[7] - s[8];
        const lbm_real m15 = s[5] - s[6];
        const lbm_real m16 = d_xy_p - d_xz_p;
        const lbm_real m17 = d_yz_p - d_xy_m;
        const lbm_real m18 = d_xz_m - d_yz_m;

        // 3. Momentos de equilíbrio exatos (projeção M * f^eq -> equivale ao BGK quando todos s_k = omega)
        const lbm_real ux2 = ux * ux, uy2 = uy * uy, uz2 = uz * uz;
        const lbm_real u_sq   = ux2 + uy2 + uz2;
        const lbm_real pxx_eq = rho * (TWO * ux2 - uy2 - uz2);
        const lbm_real pww_eq = rho * (uy2 - uz2);

        const lbm_real m1_eq  = rho * (static_cast<lbm_real>(-11.0) + static_cast<lbm_real>(19.0) * u_sq);
        const lbm_real m2_eq  = rho * (static_cast<lbm_real>(3.0)   - static_cast<lbm_real>(5.5)  * u_sq);
        const lbm_real m4_eq  = static_cast<lbm_real>(-2.0 / 3.0) * rho * ux;
        const lbm_real m6_eq  = static_cast<lbm_real>(-2.0 / 3.0) * rho * uy;
        const lbm_real m8_eq  = static_cast<lbm_real>(-2.0 / 3.0) * rho * uz;
        const lbm_real m9_eq  = pxx_eq;
        const lbm_real m10_eq = -HALF * pxx_eq;
        const lbm_real m11_eq = pww_eq;
        const lbm_real m12_eq = -HALF * pww_eq;
        const lbm_real m13_eq = rho * ux * uy;
        const lbm_real m14_eq = rho * uy * uz;
        const lbm_real m15_eq = rho * ux * uz;

        // 4. Relaxação: s_k * (m_k - m_k^eq)
        lbm_real dm1  = s_mrt[1]  * (m1  - m1_eq);
        lbm_real dm2  = s_mrt[2]  * (m2  - m2_eq);
        lbm_real dm4  = s_mrt[4]  * (m4  - m4_eq);
        lbm_real dm6  = s_mrt[6]  * (m6  - m6_eq);
        lbm_real dm8  = s_mrt[8]  * (m8  - m8_eq);
        lbm_real dm9  = s_mrt[9]  * (m9  - m9_eq);
        lbm_real dm10 = s_mrt[10] * (m10 - m10_eq);
        lbm_real dm11 = s_mrt[11] * (m11 - m11_eq);
        lbm_real dm12 = s_mrt[12] * (m12 - m12_eq);
        lbm_real dm13 = s_mrt[13] * (m13 - m13_eq);
        lbm_real dm14 = s_mrt[14] * (m14 - m14_eq);
        lbm_real dm15 = s_mrt[15] * (m15 - m15_eq);
        lbm_real dm16 = s_mrt[16] * m16;
        lbm_real dm17 = s_mrt[17] * m17;
        lbm_real dm18 = s_mrt[18] * m18;

        lbm_real dm3 = static_cast<lbm_real>(0.0);
        lbm_real dm5 = static_cast<lbm_real>(0.0);
        lbm_real dm7 = static_cast<lbm_real>(0.0);

        // 5. Termo fonte de Guo no espaço de momentos: -(1 - 0.5*s_k) * Psi_k
        if constexpr (UseForces) {
            const lbm_real u_dot_F = ux * fx + uy * fy + uz * fz;
            const lbm_real psi_xx  = TWO * ux * fx - uy * fy - uz * fz;
            const lbm_real psi_ww  = uy * fy - uz * fz;

            dm1  -= (ONE - HALF * s_mrt[1])  * (static_cast<lbm_real>(38.0)  * u_dot_F);
            dm2  -= (ONE - HALF * s_mrt[2])  * (static_cast<lbm_real>(-11.0) * u_dot_F);
            dm3   = -fx * D3Q19::inv_norm_mrt[3];
            dm4  -= (ONE - HALF * s_mrt[4])  * (static_cast<lbm_real>(-2.0 / 3.0) * fx);
            dm5   = -fy * D3Q19::inv_norm_mrt[5];
            dm6  -= (ONE - HALF * s_mrt[6])  * (static_cast<lbm_real>(-2.0 / 3.0) * fy);
            dm7   = -fz * D3Q19::inv_norm_mrt[7];
            dm8  -= (ONE - HALF * s_mrt[8])  * (static_cast<lbm_real>(-2.0 / 3.0) * fz);
            dm9  -= (ONE - HALF * s_mrt[9])  * (TWO * psi_xx);
            dm10 -= (ONE - HALF * s_mrt[10]) * (-psi_xx);
            dm11 -= (ONE - HALF * s_mrt[11]) * (TWO * psi_ww);
            dm12 -= (ONE - HALF * s_mrt[12]) * (-psi_ww);
            dm13 -= (ONE - HALF * s_mrt[13]) * (ux * fy + uy * fx);
            dm14 -= (ONE - HALF * s_mrt[14]) * (uy * fz + uz * fy);
            dm15 -= (ONE - HALF * s_mrt[15]) * (ux * fz + uz * fx);
        } else {
            (void)fx; (void)fy; (void)fz;
        }

        // 6. Normalização pelas normas inversas da matriz ortogonal de d'Humières (definidas em d_q_.hpp)
        dm1  *= D3Q19::inv_norm_mrt[1];
        dm2  *= D3Q19::inv_norm_mrt[2];
        dm4  *= D3Q19::inv_norm_mrt[4];
        dm6  *= D3Q19::inv_norm_mrt[6];
        dm8  *= D3Q19::inv_norm_mrt[8];
        dm9  *= D3Q19::inv_norm_mrt[9];
        dm10 *= D3Q19::inv_norm_mrt[10];
        dm11 *= D3Q19::inv_norm_mrt[11];
        dm12 *= D3Q19::inv_norm_mrt[12];
        dm13 *= D3Q19::inv_norm_mrt[13];
        dm14 *= D3Q19::inv_norm_mrt[14];
        dm15 *= D3Q19::inv_norm_mrt[15];
        dm16 *= D3Q19::inv_norm_mrt[16];
        dm17 *= D3Q19::inv_norm_mrt[17];
        dm18 *= D3Q19::inv_norm_mrt[18];

        // 7. Transformação inversa por pares: fp -= (E + O), fn -= (E - O)
        f0 -= (static_cast<lbm_real>(-30.0) * dm1 + static_cast<lbm_real>(12.0) * dm2);

        const lbm_real e_face = static_cast<lbm_real>(-11.0) * dm1 - static_cast<lbm_real>(4.0) * dm2;
        const lbm_real e_edge = static_cast<lbm_real>(8.0)   * dm1 + dm2;

        // Faces (p = 0, 1, 2)
        const lbm_real e_f12 = e_face - dm9 + TWO * dm10;
        const lbm_real e_w12 = dm11 - TWO * dm12;

        const lbm_real E0 = e_face + TWO * dm9 - static_cast<lbm_real>(4.0) * dm10;
        const lbm_real O0 = dm3 - static_cast<lbm_real>(4.0) * dm4;
        fp[0] -= (E0 + O0);  fn[0] -= (E0 - O0);

        const lbm_real E1 = e_f12 + e_w12;
        const lbm_real O1 = dm5 - static_cast<lbm_real>(4.0) * dm6;
        fp[1] -= (E1 + O1);  fn[1] -= (E1 - O1);

        const lbm_real E2 = e_f12 - e_w12;
        const lbm_real O2 = dm7 - static_cast<lbm_real>(4.0) * dm8;
        fp[2] -= (E2 + O2);  fn[2] -= (E2 - O2);

        // Arestas XY (p = 3, 4), XZ (p = 5, 6), YZ (p = 7, 8)
        const lbm_real e_9_10  = dm9 + dm10;
        const lbm_real e_11_12 = dm11 + dm12;

        const lbm_real t_xy = e_edge + e_9_10 + e_11_12;
        const lbm_real t_xz = e_edge + e_9_10 - e_11_12;
        const lbm_real t_yz = e_edge - TWO * e_9_10;

        const lbm_real ox_xy = dm3 + dm4 + dm16;
        const lbm_real ox_xz = dm3 + dm4 - dm16;
        const lbm_real oy_xy = dm5 + dm6 - dm17;
        const lbm_real oy_yz = dm5 + dm6 + dm17;
        const lbm_real oz_xz = dm7 + dm8 + dm18;
        const lbm_real oz_yz = dm7 + dm8 - dm18;

        const lbm_real E3 = t_xy + dm13, O3 = ox_xy + oy_xy;
        const lbm_real E4 = t_xy - dm13, O4 = ox_xy - oy_xy;
        fp[3] -= (E3 + O3);  fn[3] -= (E3 - O3);
        fp[4] -= (E4 + O4);  fn[4] -= (E4 - O4);

        const lbm_real E5 = t_xz + dm15, O5 = ox_xz + oz_xz;
        const lbm_real E6 = t_xz - dm15, O6 = ox_xz - oz_xz;
        fp[5] -= (E5 + O5);  fn[5] -= (E5 - O5);
        fp[6] -= (E6 + O6);  fn[6] -= (E6 - O6);

        const lbm_real E7 = t_yz + dm14, O7 = oy_yz + oz_yz;
        const lbm_real E8 = t_yz - dm14, O8 = oy_yz - oz_yz;
        fp[7] -= (E7 + O7);  fn[7] -= (E7 - O7);
        fp[8] -= (E8 + O8);  fn[8] -= (E8 - O8);
    }
};

// Instanciação explícita única do motor 3D completo para D3Q19
template void run_simulation<D3Q19>(Grid3D<D3Q19>& grid, const Simconfig& cfg, const SimParams& params);

} // namespace Solver3D