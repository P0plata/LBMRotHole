#ifndef SOLVER_3D_IMPL_HPP
#define SOLVER_3D_IMPL_HPP

#include "solver_3d.hpp"
#include "d_q_.hpp"
#include "forces_3d.hpp"
#include "vtk_exporter_3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <omp.h>

namespace Solver3D {

// ============================================================================
// 0. UTILITÁRIOS INTERNOS + ESPONJAS ANALÍTICAS FUNDIDAS (6 Faces + Volumes)
// ============================================================================
LBM_INLINE size_t shift_idx(size_t idx, ptrdiff_t off) noexcept {
    return static_cast<size_t>(static_cast<ptrdiff_t>(idx) + off);
}

// Equilíbrio pré-calculado para as até 10 zonas esponja (0..5 faces, 6..9 volumes internos)
template <LatticeType Lattice>
struct SpongeFeqTarget {
    lbm_real f0{0};
    lbm_real fp[Lattice::NUM_PAIRS]{};
    lbm_real fn[Lattice::NUM_PAIRS]{};
    double   rho_ref{1.0};
    uint8_t  is_sink{0};
};

template <LatticeType Lattice>
static void precompute_analytical_sponges(
    const SimParams& p,
    SpongeFeqTarget<Lattice> out[MAX_SPONGE_ZONES]) noexcept
{
    constexpr int P = Lattice::NUM_PAIRS;

    // 0..5: As 6 faces exteriores (inclui INLET/OUTLET com esponja anti-reflexão)
    for (int f = 0; f < 6; ++f) {
        const lbm_real rho  = p.face_sp_rho[f];
        const lbm_real vx   = p.face_sp_vx[f];
        const lbm_real vy   = p.face_sp_vy[f];
        const lbm_real vz   = p.face_sp_vz[f];
        const lbm_real u_sq = vx * vx + vy * vy + vz * vz;

        out[f].f0      = LBM::compute_feq0<Lattice>(rho, u_sq);
        out[f].rho_ref = static_cast<double>(rho);
        out[f].is_sink = 0;
        unroll_for<P>([&](auto k) {
            LBM::compute_feq_pair<Lattice>(k, rho, vx, vy, vz, u_sq, out[f].fp[k], out[f].fn[k]);
        });
    }

    // 6..9: Volumes esponja / sumidouros internos (SPHERE, CYLINDER X/Y/Z, BOX)
    for (int vi = 0; vi < p.num_sponge_vols; ++vi) {
        const SpongeVolumeParams& sv = p.sponge_vols[vi];
        const lbm_real u_sq = sv.vx_ref * sv.vx_ref + sv.vy_ref * sv.vy_ref + sv.vz_ref * sv.vz_ref;
        const int zid = 6 + vi;

        out[zid].f0      = LBM::compute_feq0<Lattice>(sv.rho_ref, u_sq);
        out[zid].rho_ref = static_cast<double>(sv.rho_ref);
        out[zid].is_sink = sv.is_sink;
        unroll_for<P>([&](auto k) {
            LBM::compute_feq_pair<Lattice>(k, sv.rho_ref, sv.vx_ref, sv.vy_ref, sv.vz_ref, u_sq,
                                           out[zid].fp[k], out[zid].fn[k]);
        });
    }
}

// Avalia sigma(mx, my, mz) das 6 faces (regra do max) + volumes internos (SPHERE, CYLINDER X/Y/Z, BOX)
LBM_INLINE void evaluate_analytical_sponge(
    int mx, int my, int mz, const SimParams& p,
    lbm_real& best_sig, int& best_id) noexcept
{
    constexpr lbm_real ZERO = static_cast<lbm_real>(0.0);
    constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);

    best_sig = ZERO;
    best_id  = -1;

    // 1. As 6 faces exteriores (inv_w == 0 desativa sem branch extra)
    const lbm_real t0 = (static_cast<lbm_real>(p.x_min_mem) + p.face_sp_w[0] - static_cast<lbm_real>(mx)) * p.face_sp_inv_w[0];
    if (t0 > ZERO) { const lbm_real s = p.face_sp_sig[0] * t0 * t0; if (s > best_sig) { best_sig = s; best_id = 0; } }

    const lbm_real t1 = (static_cast<lbm_real>(mx) - (static_cast<lbm_real>(p.x_max_mem) - p.face_sp_w[1])) * p.face_sp_inv_w[1];
    if (t1 > ZERO) { const lbm_real s = p.face_sp_sig[1] * t1 * t1; if (s > best_sig) { best_sig = s; best_id = 1; } }

    const lbm_real t2 = (static_cast<lbm_real>(p.y_min_mem) + p.face_sp_w[2] - static_cast<lbm_real>(my)) * p.face_sp_inv_w[2];
    if (t2 > ZERO) { const lbm_real s = p.face_sp_sig[2] * t2 * t2; if (s > best_sig) { best_sig = s; best_id = 2; } }

    const lbm_real t3 = (static_cast<lbm_real>(my) - (static_cast<lbm_real>(p.y_max_mem) - p.face_sp_w[3])) * p.face_sp_inv_w[3];
    if (t3 > ZERO) { const lbm_real s = p.face_sp_sig[3] * t3 * t3; if (s > best_sig) { best_sig = s; best_id = 3; } }

    const lbm_real t4 = (static_cast<lbm_real>(p.z_min_mem) + p.face_sp_w[4] - static_cast<lbm_real>(mz)) * p.face_sp_inv_w[4];
    if (t4 > ZERO) { const lbm_real s = p.face_sp_sig[4] * t4 * t4; if (s > best_sig) { best_sig = s; best_id = 4; } }

    const lbm_real t5 = (static_cast<lbm_real>(mz) - (static_cast<lbm_real>(p.z_max_mem) - p.face_sp_w[5])) * p.face_sp_inv_w[5];
    if (t5 > ZERO) { const lbm_real s = p.face_sp_sig[5] * t5 * t5; if (s > best_sig) { best_sig = s; best_id = 5; } }

    // 2. Volumes esponja / sumidouros internos (zero std::sqrt, zero divisões!)
    for (int vi = 0; vi < p.num_sponge_vols; ++vi) {
        const SpongeVolumeParams& sv = p.sponge_vols[vi];
        const lbm_real dx = static_cast<lbm_real>(mx) - sv.cx_mem;
        const lbm_real dy = static_cast<lbm_real>(my) - sv.cy_mem;
        const lbm_real dz = static_cast<lbm_real>(mz) - sv.cz_mem;

        lbm_real s = ZERO;
        switch (sv.shape) {
            case SpongeShape::SPHERE: {
                const lbm_real r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < sv.radius2) {
                    const lbm_real q = ONE - r2 * sv.inv_radius2;
                    s = sv.sigma_max * q * q;
                }
                break;
            }
            case SpongeShape::CYLINDER_X: {
                if (std::abs(dx) <= sv.hx) {
                    const lbm_real r2 = dy * dy + dz * dz;
                    if (r2 < sv.radius2) {
                        const lbm_real q = ONE - r2 * sv.inv_radius2;
                        s = sv.sigma_max * q * q;
                    }
                }
                break;
            }
            case SpongeShape::CYLINDER_Y: {
                if (std::abs(dy) <= sv.hy) {
                    const lbm_real r2 = dx * dx + dz * dz;
                    if (r2 < sv.radius2) {
                        const lbm_real q = ONE - r2 * sv.inv_radius2;
                        s = sv.sigma_max * q * q;
                    }
                }
                break;
            }
            case SpongeShape::CYLINDER_Z: {
                if (std::abs(dz) <= sv.hz) {
                    const lbm_real r2 = dx * dx + dy * dy;
                    if (r2 < sv.radius2) {
                        const lbm_real q = ONE - r2 * sv.inv_radius2;
                        s = sv.sigma_max * q * q;
                    }
                }
                break;
            }
            case SpongeShape::BOX: {
                const lbm_real adx = std::abs(dx);
                const lbm_real ady = std::abs(dy);
                const lbm_real adz = std::abs(dz);
                if (adx < sv.hx && ady < sv.hy && adz < sv.hz) {
                    if (sv.inv_ramp_w > ZERO) {
                        const lbm_real d_face = std::min({sv.hx - adx, sv.hy - ady, sv.hz - adz});
                        const lbm_real q = d_face * sv.inv_ramp_w;
                        s = (q < ONE) ? (sv.sigma_max * q * q) : sv.sigma_max;
                    } else {
                        s = sv.sigma_max;
                    }
                }
                break;
            }
        }

        if (s > best_sig) {
            best_sig = s;
            best_id  = 6 + vi;
        }
    }
}

// ============================================================================
// 1. MOLDE UNIFICADO DE COLISORES: Collider<Lattice, ColType>
// ============================================================================
template <LatticeType Lattice, CollisionType ColType>
struct Collider {
    static constexpr bool SUPPORTED = false;

    template <bool UseForces>
    static LBM_INLINE void collide(
        lbm_real&,
        lbm_real[Lattice::NUM_PAIRS], lbm_real[Lattice::NUM_PAIRS],
        const lbm_real[Lattice::NUM_PAIRS], const lbm_real[Lattice::NUM_PAIRS],
        lbm_real, lbm_real, lbm_real, lbm_real,
        lbm_real, lbm_real, lbm_real,
        const SimParams&) noexcept {}
};

// --- Especialização Parcial Genérica: BGK (SRT) ---
template <LatticeType Lattice>
struct Collider<Lattice, CollisionType::BGK> {
    static constexpr bool SUPPORTED = true;

    template <bool UseForces>
    static LBM_INLINE void collide(
        lbm_real& f0,
        lbm_real fp[Lattice::NUM_PAIRS], lbm_real fn[Lattice::NUM_PAIRS],
        const lbm_real s[Lattice::NUM_PAIRS], const lbm_real d[Lattice::NUM_PAIRS],
        lbm_real rho, lbm_real ux, lbm_real uy, lbm_real uz,
        lbm_real fx, lbm_real fy, lbm_real fz,
        const SimParams& p) noexcept
    {
        (void)s; (void)d;
        constexpr int P = Lattice::NUM_PAIRS;
        constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
        constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);

        const lbm_real omega = p.omega_bgk;
        const lbm_real u_sq  = ux * ux + uy * uy + uz * uz;

        f0 -= omega * (f0 - LBM::compute_feq0<Lattice>(rho, u_sq));

        lbm_real ff      = ONE;
        lbm_real u_dot_F = static_cast<lbm_real>(0.0);
        if constexpr (UseForces) {
            ff      = ONE - HALF * omega;
            u_dot_F = ux * fx + uy * fy + uz * fz;
            f0     += LBM::compute_S0_guo<Lattice>(u_dot_F, ff);
        } else {
            (void)fx; (void)fy; (void)fz;
        }

        unroll_for<P>([&](auto k) {
            lbm_real feq_p, feq_n;
            LBM::compute_feq_pair<Lattice>(k, rho, ux, uy, uz, u_sq, feq_p, feq_n);
            fp[k] -= omega * (fp[k] - feq_p);
            fn[k] -= omega * (fn[k] - feq_n);

            if constexpr (UseForces) {
                lbm_real S_p, S_n;
                LBM::compute_S_guo_pair<Lattice>(k, ux, uy, uz, fx, fy, fz, u_dot_F, ff, ff, S_p, S_n);
                fp[k] += S_p;
                fn[k] += S_n;
            }
        });
    }
};

// --- Especialização Parcial Genérica: TRT ---
template <LatticeType Lattice>
struct Collider<Lattice, CollisionType::TRT> {
    static constexpr bool SUPPORTED = true;

    template <bool UseForces>
    static LBM_INLINE void collide(
        lbm_real& f0,
        lbm_real fp[Lattice::NUM_PAIRS], lbm_real fn[Lattice::NUM_PAIRS],
        const lbm_real s[Lattice::NUM_PAIRS], const lbm_real d[Lattice::NUM_PAIRS],
        lbm_real rho, lbm_real ux, lbm_real uy, lbm_real uz,
        lbm_real fx, lbm_real fy, lbm_real fz,
        const SimParams& p) noexcept
    {
        constexpr int P = Lattice::NUM_PAIRS;
        constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
        constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);

        const lbm_real om_p = p.omega_bgk;
        const lbm_real om_m = p.omega_trt;
        const lbm_real u_sq = ux * ux + uy * uy + uz * uz;

        f0 -= om_p * (f0 - LBM::compute_feq0<Lattice>(rho, u_sq));

        lbm_real fp_fac = ONE, fm_fac = ONE;
        lbm_real u_dot_F = static_cast<lbm_real>(0.0);
        if constexpr (UseForces) {
            fp_fac  = ONE - HALF * om_p;
            fm_fac  = ONE - HALF * om_m;
            u_dot_F = ux * fx + uy * fy + uz * fz;
            f0     += LBM::compute_S0_guo<Lattice>(u_dot_F, fp_fac);
        } else {
            (void)fx; (void)fy; (void)fz;
        }

        unroll_for<P>([&](auto k) {
            lbm_real feq_plus, feq_minus;
            LBM::compute_feq_trt_pair<Lattice>(k, rho, ux, uy, uz, u_sq, feq_plus, feq_minus);

            const lbm_real corr_p = om_p * (HALF * s[k] - feq_plus);
            const lbm_real corr_m = om_m * (HALF * d[k] - feq_minus);

            fp[k] -= (corr_p + corr_m);
            fn[k] -= (corr_p - corr_m);

            if constexpr (UseForces) {
                lbm_real S_p, S_n;
                LBM::compute_S_guo_pair<Lattice>(k, ux, uy, uz, fx, fy, fz, u_dot_F, fp_fac, fm_fac, S_p, S_n);
                fp[k] += S_p;
                fn[k] += S_n;
            }
        });
    }
};

template <LatticeType Lattice>
static void validate_collider_support(CollisionType col) {
    switch (col) {
        case CollisionType::BGK:
            if constexpr (!Collider<Lattice, CollisionType::BGK>::SUPPORTED)
                throw std::runtime_error("Colisor BGK não suportado para esta rede!");
            break;
        case CollisionType::TRT:
            if constexpr (!Collider<Lattice, CollisionType::TRT>::SUPPORTED)
                throw std::runtime_error("Colisor TRT não suportado para esta rede!");
            break;
        case CollisionType::MRT:
            if constexpr (!Collider<Lattice, CollisionType::MRT>::SUPPORTED)
                throw std::runtime_error("Colisor MRT ainda não foi especializado para esta rede!");
            break;
    }
}

// ============================================================================
// 2. KERNEL DE NÓ + VARREDURA DE BLOCOS 32x8x8 (ESOTERIC TWIST + ESPONJA FUNDIDA)
// ============================================================================
template <LatticeType Lattice, CollisionType ColType, ForceModel FModel, bool HasSolid, bool HasSponge>
LBM_INLINE double esoteric_collide_node(
    int mx, int my, int mz, size_t idx, size_t pitch,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const CellType* __restrict__ flag_p,
    lbm_real* __restrict__ f0_p,
    lbm_real* __restrict__ f_pos_p,
    lbm_real* __restrict__ f_neg_p,
    const SpongeFeqTarget<Lattice> sp_feq[MAX_SPONGE_ZONES],
    const SimParams& p, int step, bool measure_sink) noexcept
{
    if constexpr (HasSolid) {
        if (flag_p[idx] == CellType::SOLID) return 0.0;
    } else {
        (void)flag_p;
    }

    constexpr int P = Lattice::NUM_PAIRS;
    constexpr bool UseForces = (FModel != ForceModel::NONE);

    lbm_real f0 = f0_p[idx];
    lbm_real fp[P], fn[P], s[P], d[P];

    lbm_real rho = f0;
    lbm_real jx  = static_cast<lbm_real>(0.0);
    lbm_real jy  = static_cast<lbm_real>(0.0);
    lbm_real jz  = static_cast<lbm_real>(0.0);

    // 1. Leitura Esoteric Twist + Pré-cálculo por pares (s, d)
    unroll_for<P>([&](auto k) {
        const size_t base  = static_cast<size_t>(k) * pitch;
        const size_t n_idx = shift_idx(idx, off[k]);

        fp[k] = f_pos_p[base + idx];
        fn[k] = f_neg_p[base + n_idx];

        s[k] = fp[k] + fn[k];
        d[k] = fp[k] - fn[k];

        rho += s[k];
        if constexpr (Lattice::cx[k] != 0) jx += Lattice::cxr[k] * d[k];
        if constexpr (Lattice::cy[k] != 0) jy += Lattice::cyr[k] * d[k];
        if constexpr (Lattice::cz[k] != 0) jz += Lattice::czr[k] * d[k];
    });

    // 2. Velocidade macroscópica + Forças on-the-fly
    lbm_real ux, uy, uz, fx, fy, fz;
    LBM::compute_velocity_and_force<FModel>(mx, my, mz, step, rho, jx, jy, jz, p, ux, uy, uz, fx, fy, fz);

    // 3. Colisão (conserva massa -> sum(f*) == rho)
    if constexpr (Collider<Lattice, ColType>::SUPPORTED) {
        Collider<Lattice, ColType>::template collide<UseForces>(
            f0, fp, fn, s, d, rho, ux, uy, uz, fx, fy, fz, p);
    }

    // 4. Esponja Analítica Fundida nos registos (zero 2ª passagem DRAM, zero Barreira 2!)
    double cell_dM_sink = 0.0;
    if constexpr (HasSponge) {
        lbm_real sig;
        int zid;
        evaluate_analytical_sponge(mx, my, mz, p, sig, zid);

        if (zid >= 0) {
            const SpongeFeqTarget<Lattice>& tgt = sp_feq[zid];
            if (measure_sink && tgt.is_sink) {
                cell_dM_sink = static_cast<double>(sig) * (static_cast<double>(rho) - tgt.rho_ref);
            }
            const lbm_real oms = static_cast<lbm_real>(1.0) - sig;
            f0 = oms * f0 + sig * tgt.f0;
            unroll_for<P>([&](auto k) {
                fp[k] = oms * fp[k] + sig * tgt.fp[k];
                fn[k] = oms * fn[k] + sig * tgt.fn[k];
            });
        }
    } else {
        (void)sp_feq; (void)measure_sink;
    }

    // 5. Escrita Esoteric Twist nos mesmos endereços da leitura, mas TROCADOS
    f0_p[idx] = f0;
    unroll_for<P>([&](auto k) {
        const size_t base  = static_cast<size_t>(k) * pitch;
        const size_t n_idx = shift_idx(idx, off[k]);

        f_neg_p[base + n_idx] = fp[k];
        f_pos_p[base + idx]   = fn[k];
    });

    return cell_dM_sink;
}

template <LatticeType Lattice, CollisionType ColType, ForceModel FModel, bool HasSolid, bool HasSponge>
static void run_block_list(
    const std::vector<Block3D>& blocks,
    Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SpongeFeqTarget<Lattice> sp_feq[MAX_SPONGE_ZONES],
    const SimParams& p, int step, bool measure_sink,
    double& thread_dM_sink) noexcept
{
    if (blocks.empty()) return;

    const size_t n_blocks = blocks.size();
    const Block3D* __restrict__ blk_p = blocks.data();

    const int sx = grid.stride_x;
    const int sy = grid.stride_y;
    const size_t pitch = grid.plane_pitch;

    const CellType* __restrict__ flag_p = grid.flag_field_ptr;
    lbm_real* __restrict__ f0_p         = grid.fluid.f0_ptr;
    lbm_real* __restrict__ f_pos_p      = grid.fluid.f_pos_ptr;
    lbm_real* __restrict__ f_neg_p      = grid.fluid.f_neg_ptr;

    #pragma omp for schedule(static) nowait
    for (size_t b = 0; b < n_blocks; ++b) {
        const Block3D blk = blk_p[b];
        const int x0  = static_cast<int>(blk.x0);
        const int y0  = static_cast<int>(blk.y0);
        const int z0  = static_cast<int>(blk.z0);
        const int bsx = static_cast<int>(blk.sx);
        const int bsy = static_cast<int>(blk.sy);
        const int bsz = static_cast<int>(blk.sz);

        double blk_dM = 0.0;

        for (int lz = 0; lz < bsz; ++lz) {
            const int mz = z0 + lz;
            const size_t z_off = static_cast<size_t>(mz) * sy;

            for (int ly = 0; ly < bsy; ++ly) {
                const int my = y0 + ly;
                const size_t row_base = (z_off + my) * sx + x0;

                if constexpr (!HasSolid && !HasSponge) {
                    if (bsx == 32) {
                        #pragma omp simd
                        for (int lx = 0; lx < 32; ++lx) {
                            esoteric_collide_node<Lattice, ColType, FModel, false, false>(
                                x0 + lx, my, mz, row_base + lx, pitch, off,
                                flag_p, f0_p, f_pos_p, f_neg_p, sp_feq, p, step, false);
                        }
                    } else {
                        for (int lx = 0; lx < bsx; ++lx) {
                            esoteric_collide_node<Lattice, ColType, FModel, false, false>(
                                x0 + lx, my, mz, row_base + lx, pitch, off,
                                flag_p, f0_p, f_pos_p, f_neg_p, sp_feq, p, step, false);
                        }
                    }
                } else if constexpr (!HasSolid && HasSponge) {
                    if (bsx == 32) {
                        #pragma omp simd reduction(+:blk_dM)
                        for (int lx = 0; lx < 32; ++lx) {
                            blk_dM += esoteric_collide_node<Lattice, ColType, FModel, false, true>(
                                x0 + lx, my, mz, row_base + lx, pitch, off,
                                flag_p, f0_p, f_pos_p, f_neg_p, sp_feq, p, step, measure_sink);
                        }
                    } else {
                        for (int lx = 0; lx < bsx; ++lx) {
                            blk_dM += esoteric_collide_node<Lattice, ColType, FModel, false, true>(
                                x0 + lx, my, mz, row_base + lx, pitch, off,
                                flag_p, f0_p, f_pos_p, f_neg_p, sp_feq, p, step, measure_sink);
                        }
                    }
                } else {
                    for (int lx = 0; lx < bsx; ++lx) {
                        blk_dM += esoteric_collide_node<Lattice, ColType, FModel, true, HasSponge>(
                            x0 + lx, my, mz, row_base + lx, pitch, off,
                            flag_p, f0_p, f_pos_p, f_neg_p, sp_feq, p, step, measure_sink);
                    }
                }
            }
        }

        if constexpr (HasSponge) {
            thread_dM_sink += blk_dM;
        }
    }
}

template <LatticeType Lattice, CollisionType ColType, ForceModel FModel>
static void run_buckets(
    const BlockBuckets& buckets,
    Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SpongeFeqTarget<Lattice> sp_feq[MAX_SPONGE_ZONES],
    const SimParams& p, int step, bool measure_sink,
    double& thread_dM_sink) noexcept
{
    run_block_list<Lattice, ColType, FModel, false, false>(buckets.pure_fluid,       grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
    run_block_list<Lattice, ColType, FModel, false, true >(buckets.sponge_only,      grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
    run_block_list<Lattice, ColType, FModel, true,  false>(buckets.solid_only,       grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
    run_block_list<Lattice, ColType, FModel, true,  true >(buckets.solid_and_sponge, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
}

template <LatticeType Lattice, CollisionType ColType>
static void dispatch_force_for_buckets(
    const BlockBuckets& buckets, ForceModel fmodel,
    Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SpongeFeqTarget<Lattice> sp_feq[MAX_SPONGE_ZONES],
    const SimParams& p, int step, bool measure_sink,
    double& thread_dM_sink) noexcept
{
    switch (fmodel) {
        case ForceModel::NONE:
            run_buckets<Lattice, ColType, ForceModel::NONE>(buckets, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case ForceModel::CONSTANT:
            run_buckets<Lattice, ColType, ForceModel::CONSTANT>(buckets, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case ForceModel::GRAVITY_BONDI:
            run_buckets<Lattice, ColType, ForceModel::GRAVITY_BONDI>(buckets, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case ForceModel::GRAVITY_ROTATING:
            run_buckets<Lattice, ColType, ForceModel::GRAVITY_ROTATING>(buckets, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case ForceModel::CUSTOM:
            run_buckets<Lattice, ColType, ForceModel::CUSTOM>(buckets, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
    }
}

template <LatticeType Lattice>
static void dispatch_buckets(
    const BlockBuckets& buckets, CollisionType col, ForceModel fmodel,
    Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SpongeFeqTarget<Lattice> sp_feq[MAX_SPONGE_ZONES],
    const SimParams& p, int step, bool measure_sink,
    double& thread_dM_sink) noexcept
{
    if (buckets.empty()) return;
    switch (col) {
        case CollisionType::BGK:
            dispatch_force_for_buckets<Lattice, CollisionType::BGK>(buckets, fmodel, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case CollisionType::TRT:
            dispatch_force_for_buckets<Lattice, CollisionType::TRT>(buckets, fmodel, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
        case CollisionType::MRT:
            dispatch_force_for_buckets<Lattice, CollisionType::MRT>(buckets, fmodel, grid, off, sp_feq, p, step, measure_sink, thread_dM_sink);
            break;
    }
}

// ============================================================================
// 3. PAREDES SÓLIDAS E CURVAS DE BOUZIDI (No Esoteric Twist, ANTES do swap!)
// ============================================================================
template <LatticeType Lattice>
static void apply_wall_links(
    Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS]) noexcept
{
    constexpr int P = Lattice::NUM_PAIRS;
    constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
    constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);
    constexpr lbm_real TWO  = static_cast<lbm_real>(2.0);

    const size_t n_links = grid.wall_links.size();
    const size_t pitch   = grid.plane_pitch;

    const lbm_int* __restrict__ xf_p  = grid.wall_links.fluid_idx.data();
    const lbm_int* __restrict__ xff_p = grid.wall_links.neighbor_f.data();
    const float*   __restrict__ q_p   = grid.wall_links.q_frac.data();
    const uint8_t* __restrict__ dir_p = grid.wall_links.dir.data();

    lbm_real* __restrict__ f_pos_p = grid.fluid.f_pos_ptr;
    lbm_real* __restrict__ f_neg_p = grid.fluid.f_neg_ptr;

    #pragma omp for schedule(static)
    for (size_t i = 0; i < n_links; ++i) {
        const size_t   xf  = static_cast<size_t>(xf_p[i]);
        const size_t   xff = static_cast<size_t>(xff_p[i]);
        const lbm_real q   = static_cast<lbm_real>(q_p[i]);
        const int      d   = static_cast<int>(dir_p[i]);

        if (d < P) {
            const size_t base = static_cast<size_t>(d) * pitch;
            const size_t xs   = shift_idx(xf, off[d]);
            const lbm_real f_d_xf = f_neg_p[base + xs];
            lbm_real f_refl;

            if (q == HALF) {
                f_refl = f_d_xf;
            } else if (q < HALF) {
                const size_t xff_shifted = shift_idx(xff, off[d]);
                f_refl = (TWO * q) * f_d_xf + (ONE - TWO * q) * f_neg_p[base + xff_shifted];
            } else {
                const lbm_real inv_2q = HALF / q;
                f_refl = inv_2q * f_d_xf + (ONE - inv_2q) * f_pos_p[base + xf];
            }
            f_pos_p[base + xs] = f_refl;
        } else {
            const int p = d - P;
            const size_t base = static_cast<size_t>(p) * pitch;
            const lbm_real f_d_xf = f_pos_p[base + xf];
            lbm_real f_refl;

            if (q == HALF) {
                f_refl = f_d_xf;
            } else if (q < HALF) {
                f_refl = (TWO * q) * f_d_xf + (ONE - TWO * q) * f_pos_p[base + xff];
            } else {
                const lbm_real inv_2q = HALF / q;
                const size_t xf_shifted = shift_idx(xf, off[p]);
                f_refl = inv_2q * f_d_xf + (ONE - inv_2q) * f_neg_p[base + xf_shifted];
            }
            f_neg_p[base + xf] = f_refl;
        }
    }
}

// ============================================================================
// 4. SINCRONIZAÇÃO DE HALO PERIÓDICO 3D EM 3 PASSES (X -> Y -> Z)
// ============================================================================
template <LatticeType Lattice>
static void sync_periodic_halo(Grid3D<Lattice>& grid, bool per_x, bool per_y, bool per_z) noexcept {
    constexpr int P  = Lattice::NUM_PAIRS;
    constexpr int HX = Grid3D<Lattice>::HALO_X;
    constexpr int HY = Grid3D<Lattice>::HALO_Y;
    constexpr int HZ = Grid3D<Lattice>::HALO_Z;

    const int nx = grid.nx, ny = grid.ny, nz = grid.nz;
    const int sx = grid.stride_x, sy = grid.stride_y, sz = grid.stride_z;
    const size_t pitch = grid.plane_pitch;

    const int x_min = HX, x_max = HX + nx - 1;
    const int y_min = HY, y_max = HY + ny - 1;
    const int z_min = HZ, z_max = HZ + nz - 1;

    lbm_real* __restrict__ f_pos = grid.fluid.f_pos_ptr;
    lbm_real* __restrict__ f_neg = grid.fluid.f_neg_ptr;

    if (per_x) {
        #pragma omp for schedule(static)
        for (int mz = 0; mz < sz; ++mz) {
            const bool z_real = (mz >= z_min && mz <= z_max);
            for (int my = 0; my < sy; ++my) {
                const bool yz_real = z_real && (my >= y_min && my <= y_max);
                const size_t row = (static_cast<size_t>(mz) * sy + my) * sx;

                unroll_for<P>([&](auto k) {
                    constexpr int cx = Lattice::cx[k];
                    if constexpr (cx > 0) {
                        const size_t base = static_cast<size_t>(k) * pitch + row;
                        for (int h = 0; h < cx; ++h) {
                            f_pos[base + x_min + h] = f_pos[base + x_max + 1 + h];
                            if (yz_real) {
                                f_neg[base + x_max + 1 + h] = f_neg[base + x_min + h];
                            }
                        }
                    }
                });
            }
        }
    }

    if (per_y) {
        #pragma omp for schedule(static)
        for (int mz = 0; mz < sz; ++mz) {
            const bool z_real = (mz >= z_min && mz <= z_max);
            const size_t z_off = static_cast<size_t>(mz) * sy * sx;

            unroll_for<P>([&](auto k) {
                constexpr int cx = Lattice::cx[k];
                constexpr int cy = Lattice::cy[k];
                if constexpr (cy != 0) {
                    constexpr int abs_cy = (cy > 0) ? cy : -cy;
                    const size_t base = static_cast<size_t>(k) * pitch + z_off;

                    for (int h = 0; h < abs_cy; ++h) {
                        const size_t y_int  = static_cast<size_t>((cy > 0) ? (y_min + h)     : (y_max - h))     * sx;
                        const size_t y_halo = static_cast<size_t>((cy > 0) ? (y_max + 1 + h) : (y_min - 1 - h)) * sx;

                        for (int mx = x_min; mx <= x_max; ++mx) {
                            f_pos[base + y_int + mx] = f_pos[base + y_halo + mx];
                        }
                        if (z_real) {
                            for (int mx = x_min; mx <= x_max + cx; ++mx) {
                                f_neg[base + y_halo + mx] = f_neg[base + y_int + mx];
                            }
                        }
                    }
                }
            });
        }
    }

    if (per_z) {
        #pragma omp for schedule(static)
        for (int my = 0; my < sy; ++my) {
            const bool y_real = (my >= y_min && my <= y_max);
            const size_t y_off = static_cast<size_t>(my) * sx;

            unroll_for<P>([&](auto k) {
                constexpr int cx = Lattice::cx[k];
                constexpr int cz = Lattice::cz[k];
                if constexpr (cz != 0) {
                    constexpr int abs_cz = (cz > 0) ? cz : -cz;
                    const size_t base = static_cast<size_t>(k) * pitch + y_off;

                    for (int h = 0; h < abs_cz; ++h) {
                        const size_t z_int  = static_cast<size_t>((cz > 0) ? (z_min + h)     : (z_max - h))     * sy * sx;
                        const size_t z_halo = static_cast<size_t>((cz > 0) ? (z_max + 1 + h) : (z_min - 1 - h)) * sy * sx;

                        if (y_real) {
                            for (int mx = x_min; mx <= x_max; ++mx) {
                                f_pos[base + z_int + mx] = f_pos[base + z_halo + mx];
                            }
                        }
                        for (int mx = x_min; mx <= x_max + cx; ++mx) {
                            f_neg[base + z_halo + mx] = f_neg[base + z_int + mx];
                        }
                    }
                }
            });
        }
    }
}

// ============================================================================
// 5. FRONTEIRAS ABERTAS 3D (DEPOIS de swap_halves + sync_periodic_halo!)
// ============================================================================
template <LatticeType Lattice, bool IsInlet, ForceModel FModel>
static void apply_open_boundaries_impl(
    Grid3D<Lattice>& grid,
    const OpenBoundaryList& nodes,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SimParams& p, int step) noexcept
{
    constexpr int P = Lattice::NUM_PAIRS;
    constexpr lbm_real TWO = static_cast<lbm_real>(2.0);

    const size_t n_nodes = nodes.size();
    const int sx = grid.stride_x;
    const int sy = grid.stride_y;
    const size_t pitch = grid.plane_pitch;

    const lbm_int*  __restrict__ idx_p = nodes.idx.data();
    const lbm_real* __restrict__ rho_p = nodes.rho.data();
    const lbm_real* __restrict__ vx_p  = nodes.vx.data();
    const lbm_real* __restrict__ vy_p  = nodes.vy.data();
    const lbm_real* __restrict__ vz_p  = nodes.vz.data();
    const int8_t*   __restrict__ nx_p  = nodes.nx.data();
    const int8_t*   __restrict__ ny_p  = nodes.ny.data();
    const int8_t*   __restrict__ nz_p  = nodes.nz.data();

    const lbm_real* __restrict__ f0_p = grid.fluid.f0_ptr;
    lbm_real* __restrict__ f_pos_p    = grid.fluid.f_pos_ptr;
    lbm_real* __restrict__ f_neg_p    = grid.fluid.f_neg_ptr;

    #pragma omp for schedule(static)
    for (size_t i = 0; i < n_nodes; ++i) {
        const size_t idx  = static_cast<size_t>(idx_p[i]);
        const int    nx_n = static_cast<int>(nx_p[i]);
        const int    ny_n = static_cast<int>(ny_p[i]);
        const int    nz_n = static_cast<int>(nz_p[i]);

        const lbm_real rho_w = rho_p[i];
        lbm_real ux_w, uy_w, uz_w;

        if constexpr (IsInlet) {
            ux_w = vx_p[i];
            uy_w = vy_p[i];
            uz_w = vz_p[i];
        } else {
            const ptrdiff_t in_off = static_cast<ptrdiff_t>(nx_n)
                                   + static_cast<ptrdiff_t>(ny_n) * sx
                                   + static_cast<ptrdiff_t>(nz_n) * sx * sy;
            const size_t idx_in = shift_idx(idx, in_off);

            lbm_real rho_in = f0_p[idx_in];
            lbm_real jx_in  = static_cast<lbm_real>(0.0);
            lbm_real jy_in  = static_cast<lbm_real>(0.0);
            lbm_real jz_in  = static_cast<lbm_real>(0.0);

            unroll_for<P>([&](auto k) {
                const size_t base   = static_cast<size_t>(k) * pitch;
                const lbm_real fp_v = f_pos_p[base + idx_in];
                const lbm_real fn_v = f_neg_p[base + shift_idx(idx_in, off[k])];
                rho_in += (fp_v + fn_v);
                const lbm_real diff = fp_v - fn_v;
                if constexpr (Lattice::cx[k] != 0) jx_in += Lattice::cxr[k] * diff;
                if constexpr (Lattice::cy[k] != 0) jy_in += Lattice::cyr[k] * diff;
                if constexpr (Lattice::cz[k] != 0) jz_in += Lattice::czr[k] * diff;
            });

            const int mx_in  = static_cast<int>(idx_in % static_cast<size_t>(sx));
            const size_t tmp = idx_in / static_cast<size_t>(sx);
            const int my_in  = static_cast<int>(tmp % static_cast<size_t>(sy));
            const int mz_in  = static_cast<int>(tmp / static_cast<size_t>(sy));

            lbm_real dummy_fx, dummy_fy, dummy_fz;
            LBM::compute_velocity_and_force<FModel>(
                mx_in, my_in, mz_in, step, rho_in, jx_in, jy_in, jz_in, p,
                ux_w, uy_w, uz_w, dummy_fx, dummy_fy, dummy_fz);
        }

        const lbm_real u_sq_w = ux_w * ux_w + uy_w * uy_w + uz_w * uz_w;

        unroll_for<P>([&](auto k) {
            const int dot = Lattice::cx[k] * nx_n + Lattice::cy[k] * ny_n + Lattice::cz[k] * nz_n;
            if (dot > 0) {
                const size_t base = static_cast<size_t>(k) * pitch;
                lbm_real feq_plus, feq_minus;
                LBM::compute_feq_trt_pair<Lattice>(k, rho_w, ux_w, uy_w, uz_w, u_sq_w, feq_plus, feq_minus);
                const lbm_real f_out = f_neg_p[base + idx];

                if constexpr (IsInlet) {
                    f_pos_p[base + idx] = f_out + TWO * feq_minus;
                } else {
                    f_pos_p[base + idx] = -f_out + TWO * feq_plus;
                }
            } else if (dot < 0) {
                const size_t base  = static_cast<size_t>(k) * pitch;
                const size_t n_idx = shift_idx(idx, off[k]);
                lbm_real feq_plus, feq_minus;
                LBM::compute_feq_trt_pair<Lattice>(k, rho_w, ux_w, uy_w, uz_w, u_sq_w, feq_plus, feq_minus);
                const lbm_real f_out = f_pos_p[base + n_idx];

                if constexpr (IsInlet) {
                    f_neg_p[base + n_idx] = f_out - TWO * feq_minus;
                } else {
                    f_neg_p[base + n_idx] = -f_out + TWO * feq_plus;
                }
            }
        });
    }
}

template <LatticeType Lattice, bool IsInlet>
static void apply_open_boundaries(
    Grid3D<Lattice>& grid,
    const OpenBoundaryList& nodes,
    ForceModel fmodel,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SimParams& p, int step) noexcept
{
    if (nodes.empty()) return;
    switch (fmodel) {
        case ForceModel::NONE:
            apply_open_boundaries_impl<Lattice, IsInlet, ForceModel::NONE>(grid, nodes, off, p, step);
            break;
        case ForceModel::CONSTANT:
            apply_open_boundaries_impl<Lattice, IsInlet, ForceModel::CONSTANT>(grid, nodes, off, p, step);
            break;
        case ForceModel::GRAVITY_BONDI:
            apply_open_boundaries_impl<Lattice, IsInlet, ForceModel::GRAVITY_BONDI>(grid, nodes, off, p, step);
            break;
        case ForceModel::GRAVITY_ROTATING:
            apply_open_boundaries_impl<Lattice, IsInlet, ForceModel::GRAVITY_ROTATING>(grid, nodes, off, p, step);
            break;
        case ForceModel::CUSTOM:
            apply_open_boundaries_impl<Lattice, IsInlet, ForceModel::CUSTOM>(grid, nodes, off, p, step);
            break;
    }
}

// ============================================================================
// 6. DIAGNÓSTICOS C2 (Acumulação hierárquica por Bloco 32x8x8 em double)
// ============================================================================
template <LatticeType Lattice, ForceModel FModel>
static void accumulate_diag_list(
    const std::vector<Block3D>& blocks,
    const Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SimParams& p, int step,
    double flux_R, double r_lo2, double r_hi2,
    double& total_mass, double& shell_sum,
    size_t& shell_cnt, size_t& nan_cnt, double& max_u2) noexcept
{
    if (blocks.empty()) return;
    constexpr int P = Lattice::NUM_PAIRS;

    const size_t n_blocks = blocks.size();
    const Block3D* __restrict__ blk_p = blocks.data();
    const int sx = grid.stride_x;
    const int sy = grid.stride_y;
    const size_t pitch = grid.plane_pitch;
    const bool do_shell = (flux_R > 0.0);

    const CellType* __restrict__ flag_p  = grid.flag_field_ptr;
    const lbm_real* __restrict__ f0_p    = grid.fluid.f0_ptr;
    const lbm_real* __restrict__ f_pos_p = grid.fluid.f_pos_ptr;
    const lbm_real* __restrict__ f_neg_p = grid.fluid.f_neg_ptr;

    #pragma omp for reduction(+:total_mass, shell_sum, shell_cnt, nan_cnt) reduction(max:max_u2) schedule(static)
    for (size_t b = 0; b < n_blocks; ++b) {
        const Block3D blk = blk_p[b];
        const int x0 = static_cast<int>(blk.x0), bsx = static_cast<int>(blk.sx);
        const int y0 = static_cast<int>(blk.y0), bsy = static_cast<int>(blk.sy);
        const int z0 = static_cast<int>(blk.z0), bsz = static_cast<int>(blk.sz);

        double blk_mass      = 0.0;
        double blk_shell_sum = 0.0;
        double blk_max_u2    = 0.0;
        size_t blk_shell_cnt = 0;
        size_t blk_nan       = 0;

        for (int lz = 0; lz < bsz; ++lz) {
            const int mz = z0 + lz;
            const size_t z_off = static_cast<size_t>(mz) * sy;
            const double dz = static_cast<double>(mz) - static_cast<double>(p.cz_mem);

            for (int ly = 0; ly < bsy; ++ly) {
                const int my = y0 + ly;
                const size_t row_base = (z_off + my) * sx + x0;
                const double dy = static_cast<double>(my) - static_cast<double>(p.cy_mem);

                for (int lx = 0; lx < bsx; ++lx) {
                    const size_t idx = row_base + lx;
                    if (flag_p[idx] == CellType::SOLID) continue;

                    const int mx = x0 + lx;
                    lbm_real rho = f0_p[idx];
                    lbm_real jx  = static_cast<lbm_real>(0.0);
                    lbm_real jy  = static_cast<lbm_real>(0.0);
                    lbm_real jz  = static_cast<lbm_real>(0.0);

                    unroll_for<P>([&](auto k) {
                        const size_t base   = static_cast<size_t>(k) * pitch;
                        const lbm_real fp_v = f_pos_p[base + idx];
                        const lbm_real fn_v = f_neg_p[base + shift_idx(idx, off[k])];
                        rho += (fp_v + fn_v);
                        const lbm_real diff = fp_v - fn_v;
                        if constexpr (Lattice::cx[k] != 0) jx += Lattice::cxr[k] * diff;
                        if constexpr (Lattice::cy[k] != 0) jy += Lattice::cyr[k] * diff;
                        if constexpr (Lattice::cz[k] != 0) jz += Lattice::czr[k] * diff;
                    });

                    lbm_real ux, uy, uz, dummy_fx, dummy_fy, dummy_fz;
                    LBM::compute_velocity_and_force<FModel>(
                        mx, my, mz, step, rho, jx, jy, jz, p,
                        ux, uy, uz, dummy_fx, dummy_fy, dummy_fz);

                    if (!std::isfinite(rho) || !std::isfinite(ux) || !std::isfinite(uy) || !std::isfinite(uz)) {
                        blk_nan++;
                        continue;
                    }

                    blk_mass += static_cast<double>(rho);
                    const double u2 = static_cast<double>(ux) * ux
                                    + static_cast<double>(uy) * uy
                                    + static_cast<double>(uz) * uz;
                    if (u2 > blk_max_u2) blk_max_u2 = u2;

                    if (do_shell) {
                        const double dx = static_cast<double>(mx) - static_cast<double>(p.cx_mem);
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 >= r_lo2 && r2 < r_hi2) {
                            const double r = std::sqrt(r2);
                            const double u_dot_r = static_cast<double>(ux) * dx
                                                 + static_cast<double>(uy) * dy
                                                 + static_cast<double>(uz) * dz;
                            blk_shell_sum += -static_cast<double>(rho) * r * u_dot_r;
                            blk_shell_cnt++;
                        }
                    }
                }
            }
        }

        total_mass += blk_mass;
        shell_sum  += blk_shell_sum;
        shell_cnt  += blk_shell_cnt;
        nan_cnt    += blk_nan;
        if (blk_max_u2 > max_u2) max_u2 = blk_max_u2;
    }
}

template <LatticeType Lattice, ForceModel FModel>
static void accumulate_diag_buckets(
    const BlockBuckets& buckets,
    const Grid3D<Lattice>& grid,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SimParams& p, int step,
    double flux_R, double r_lo2, double r_hi2,
    double& total_mass, double& shell_sum,
    size_t& shell_cnt, size_t& nan_cnt, double& max_u2) noexcept
{
    accumulate_diag_list<Lattice, FModel>(buckets.pure_fluid,       grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
    accumulate_diag_list<Lattice, FModel>(buckets.sponge_only,      grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
    accumulate_diag_list<Lattice, FModel>(buckets.solid_only,       grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
    accumulate_diag_list<Lattice, FModel>(buckets.solid_and_sponge, grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
}

template <LatticeType Lattice>
static void dispatch_diagnostics(
    const Grid3D<Lattice>& grid,
    ForceModel fmodel,
    const ptrdiff_t off[Lattice::NUM_PAIRS],
    const SimParams& p, int step,
    double flux_R, double r_lo2, double r_hi2,
    double& total_mass, double& shell_sum,
    size_t& shell_cnt, size_t& nan_cnt, double& max_u2) noexcept
{
    auto run_for = [&](auto tag_model) {
        constexpr ForceModel FM = decltype(tag_model)::value;
        accumulate_diag_buckets<Lattice, FM>(grid.outer_blocks, grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
        accumulate_diag_buckets<Lattice, FM>(grid.inner_blocks, grid, off, p, step, flux_R, r_lo2, r_hi2, total_mass, shell_sum, shell_cnt, nan_cnt, max_u2);
    };

    switch (fmodel) {
        case ForceModel::NONE:             run_for(std::integral_constant<ForceModel, ForceModel::NONE>{}); break;
        case ForceModel::CONSTANT:         run_for(std::integral_constant<ForceModel, ForceModel::CONSTANT>{}); break;
        case ForceModel::GRAVITY_BONDI:    run_for(std::integral_constant<ForceModel, ForceModel::GRAVITY_BONDI>{}); break;
        case ForceModel::GRAVITY_ROTATING: run_for(std::integral_constant<ForceModel, ForceModel::GRAVITY_ROTATING>{}); break;
        case ForceModel::CUSTOM:           run_for(std::integral_constant<ForceModel, ForceModel::CUSTOM>{}); break;
    }
}

// ============================================================================
// 7. LOOP PRINCIPAL DA SIMULAÇÃO 3D
// ============================================================================
template <LatticeType Lattice>
void run_simulation(Grid3D<Lattice>& grid, const Simconfig& cfg, const SimParams& params) {
    validate_collider_support<Lattice>(cfg.outer_collision);
    if (!grid.inner_blocks.empty()) {
        validate_collider_support<Lattice>(cfg.inner_collision);
    }

    if (cfg.num_threads > 0) {
        omp_set_num_threads(cfg.num_threads);
    }

    constexpr int P = Lattice::NUM_PAIRS;
    ptrdiff_t off[P];
    for (int k = 0; k < P; ++k) {
        off[k] = LBM::neighbor_offset<Lattice>(k, grid.stride_x, grid.stride_y);
    }

    SpongeFeqTarget<Lattice> sponge_feq[MAX_SPONGE_ZONES]{};
    precompute_analytical_sponges<Lattice>(params, sponge_feq);

    const bool per_x = (cfg.faces[0].condition == BoundaryCondition::PERIODIC);
    const bool per_y = (cfg.faces[2].condition == BoundaryCondition::PERIODIC);
    const bool per_z = (cfg.faces[4].condition == BoundaryCondition::PERIODIC);

    const bool has_walls   = !grid.wall_links.empty();
    const bool has_inlets  = !grid.inlet_nodes.empty();
    const bool has_outlets = !grid.outlet_nodes.empty();

    const bool do_diag = (cfg.diag_freq > 0);
    std::ofstream diag_csv;
    if (do_diag && !cfg.diag_csv_path.empty()) {
        diag_csv.open(cfg.diag_csv_path);
        if (!diag_csv.is_open()) {
            throw std::runtime_error("Não foi possível abrir o ficheiro CSV de diagnósticos: " + cfg.diag_csv_path);
        }
        diag_csv << "step,total_mass,dM_dt_sink,dM_dt_shell,max_mach,nan_count\n";
    }

    const double flux_R = static_cast<double>(cfg.diag_flux_radius);
    const double r_lo   = std::max(0.0, flux_R - 0.5);
    const double r_hi   = flux_R + 0.5;
    const double r_lo2  = r_lo * r_lo;
    const double r_hi2  = r_hi * r_hi;
    constexpr double FOUR_PI = 4.0 * 3.14159265358979323846;

    double dM_sink_accum = 0.0;
    double diag_mass     = 0.0;
    double diag_shell    = 0.0;
    double diag_max_u2   = 0.0;
    size_t diag_shell_n  = 0;
    size_t diag_nan      = 0;
    bool   abort_sim     = false;

    #pragma omp parallel
    {
        double thread_dM_sink = 0.0;

        for (int step = 0; step <= cfg.max_steps; ++step) {

            // --- FASE 0A: Diagnósticos C2 (a cada diag_freq passos) ---
            if (do_diag && (step % cfg.diag_freq == 0)) {
                #pragma omp single
                {
                    dM_sink_accum = 0.0;
                    diag_mass     = 0.0;
                    diag_shell    = 0.0;
                    diag_max_u2   = 0.0;
                    diag_shell_n  = 0;
                    diag_nan      = 0;
                }

                if (thread_dM_sink != 0.0) {
                    #pragma omp atomic
                    dM_sink_accum += thread_dM_sink;
                    thread_dM_sink = 0.0;
                }

                dispatch_diagnostics<Lattice>(
                    grid, cfg.force_model, off, params, step,
                    flux_R, r_lo2, r_hi2,
                    diag_mass, diag_shell, diag_shell_n, diag_nan, diag_max_u2);

                #pragma omp barrier

                #pragma omp single
                {
                    const double max_mach    = std::sqrt(diag_max_u2 * static_cast<double>(Lattice::inv_cs2));
                    const double dM_dt_sink  = (step > 0) ? (dM_sink_accum / static_cast<double>(cfg.diag_freq)) : 0.0;
                    const double dM_dt_shell = (diag_shell_n > 0) ? (FOUR_PI * diag_shell / static_cast<double>(diag_shell_n)) : 0.0;

                    if (diag_csv.is_open()) {
                        diag_csv << step << ","
                                 << std::scientific << std::setprecision(10) << diag_mass << ","
                                 << std::setprecision(8) << dM_dt_sink << ","
                                 << std::setprecision(8) << dM_dt_shell << ","
                                 << std::fixed << std::setprecision(6) << max_mach << ","
                                 << diag_nan << "\n";
                        diag_csv.flush();
                    }

                    if (diag_nan > 0) {
                        std::cerr << "\n[ALERTA INSTABILIDADE] Detetados " << diag_nan
                                  << " nós NaN/Inf no passo " << step << "! A abortar simulação.\n";
                        abort_sim = true;
                    }
                }
            }

            if (abort_sim) break;

            // --- FASE 0B: Exportação VTK (Slices 2D e/ou Volume 3D) ---
            const bool do_slices = (cfg.export_freq_slices > 0 && (step % cfg.export_freq_slices == 0));
            const bool do_vol3d  = (cfg.export_freq_3d     > 0 && (step % cfg.export_freq_3d     == 0));

            if (do_slices || do_vol3d) {
                #pragma omp single
                {
                    const double t0 = omp_get_wtime();
                    if (do_slices) VTKExporter3D::export_slices<Lattice>(grid, cfg, params, step);
                    if (do_vol3d)  VTKExporter3D::export_volume_3d<Lattice>(grid, cfg, params, step);
                    grid.vtk_io_time_sec += (omp_get_wtime() - t0);
                }
            }

            if (step == cfg.max_steps) break;

            // --- FASE 1: Blocos 32x8x8 + Esponjas Fundidas (todos com nowait -> 1 ÚNICA BARREIRA!) ---
            dispatch_buckets<Lattice>(grid.outer_blocks, cfg.outer_collision, cfg.force_model,
                                      grid, off, sponge_feq, params, step, do_diag, thread_dM_sink);
            dispatch_buckets<Lattice>(grid.inner_blocks, cfg.inner_collision, cfg.force_model,
                                      grid, off, sponge_feq, params, step, do_diag, thread_dM_sink);
            #pragma omp barrier

            // --- FASE 2: Paredes Sólidas / Bouzidi (antes do swap, barreira implícita) ---
            if (has_walls) {
                apply_wall_links<Lattice>(grid, off);
            }

            // --- FASE 3: Troca de Metades do Esoteric Twist (1 ns, barreira implícita no fim) ---
            #pragma omp single
            {
                grid.fluid.swap_halves();
            }

            // --- FASE 4: Sincronização do Halo Periódico 3D em 3 Passes (X -> Y -> Z) ---
            if (per_x || per_y || per_z) {
                sync_periodic_halo<Lattice>(grid, per_x, per_y, per_z);
            }

            // --- FASE 5: Fronteiras Abertas 3D (Ladd INLET + Ginzburg OUTLET) ---
            if (has_inlets) {
                apply_open_boundaries<Lattice, true>(grid, grid.inlet_nodes, cfg.force_model, off, params, step);
            }
            if (has_outlets) {
                apply_open_boundaries<Lattice, false>(grid, grid.outlet_nodes, cfg.force_model, off, params, step);
            }
        }
    }
}

} // namespace Solver3D

#endif // SOLVER_3D_IMPL_HPP