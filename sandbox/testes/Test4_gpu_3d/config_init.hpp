#ifndef CONFIG_INIT_HPP
#define CONFIG_INIT_HPP

#include "types.hpp"
#include "grid.hpp"
#include <stdexcept>
#include <string>
#include <vector>

// ============================================================================
// CONFIGURAÇÃO DE FRONTEIRAS E OBSTÁCULOS 3D (Apenas no Host / JSON)
// ============================================================================
struct BoundaryFaceConfig {
    BoundaryCondition condition{BoundaryCondition::PERIODIC};
    CellType          cell_type{CellType::FLUID};
    lbm_real          rho{static_cast<lbm_real>(1.0)};
    lbm_real          vx{0}, vy{0}, vz{0};
    int               sponge_width{0};
    float             sponge_sigma_max{0.0f};
};

struct ObstacleConfig3D {
    std::string type{"PROCEDURAL"};    // "PROCEDURAL" ou "FILE"
    std::string format{"SPHERE"};      // "SPHERE", "CYLINDER" (ou CYLINDER_X/Y/Z), "BOX", "RAW"
    std::string axis{"Z"};             // Para format == "CYLINDER": "X", "Y" ou "Z"
    std::string filename{""};          // Caminho do ficheiro .raw 3D (apenas para typeboundary == SOLID)
    CellType    typeboundary{CellType::SOLID}; // SOLID ou SPONGE

    // SPHERE e CYLINDER: centro físico (ex: 63.5). BOX e RAW: canto mínimo (x0, y0, z0).
    lbm_real offset_x{0}, offset_y{0}, offset_z{0};
    lbm_real radius{0};
    int      obj_nx{0}, obj_ny{0}, obj_nz{0}; // Dimensões da BOX/RAW ou comprimento axial do CYLINDER (0 = infinito)

    // Parâmetros de esponja/sumidouro (quando typeboundary == SPONGE)
    int      sponge_width{0};          // Para BOX SPONGE: espessura da rampa suave nas bordas (0 = constante)
    float    sponge_sigma_max{0.0f};
    lbm_real rho{static_cast<lbm_real>(1.0)};
    lbm_real vx{0}, vy{0}, vz{0};
    bool     is_sink{false};           // true = entra na medição dM/dt de Bondi; false = esponja normal
};

// ============================================================================
// CONFIGURAÇÃO GLOBAL DA SIMULAÇÃO 3D (Lida do config.json)
// ============================================================================
struct Simconfig {
    // 1. Simulação e Hardware
    int      nx{128}, ny{128}, nz{128};
    int      max_steps{10000};
    int      num_threads{0};
    size_t   max_allowed_bytes{0};

    // 2. Estado Inicial
    InitMode init_mode{InitMode::UNIFORM};
    lbm_real rho0{static_cast<lbm_real>(1.0)};
    lbm_real ux0{0}, uy0{0}, uz0{0};

    // 3. Colisão e Zonas de Blocos 32x8x8 (Suporta Modo Híbrido TRT fora + MRT no centro!)
    CollisionType outer_collision{CollisionType::TRT};
    CollisionType inner_collision{CollisionType::TRT};
    lbm_real      inner_zone_radius{0};
    lbm_real      tau_BGK{static_cast<lbm_real>(0.65)};
    lbm_real      tau_TRT{static_cast<lbm_real>(-1.0)}; // <= 0 -> parâmetro mágico Lambda = 1/4
    std::string   tau_MRT_filename{""};
    lbm_real      s_mrt[MAX_Q]{};

    // 4. Modelo de Forças (On-the-fly)
    ForceModel force_model{ForceModel::NONE};
    lbm_real   center_x{0}, center_y{0}, center_z{0};
    lbm_real   g_mass{0};
    lbm_real   softening_eps{static_cast<lbm_real>(5.0)};
    lbm_real   omega_z{0};
    lbm_real   const_fx{0}, const_fy{0}, const_fz{0};
    lbm_real   custom_force_params[4]{0, 0, 0, 0};

    // 5. Diagnósticos CSV (Bondi dM/dt, conservação de massa, Ma_max, deteção de NaN)
    int         diag_freq{100};
    std::string diag_csv_path{"diagnostics.csv"};
    lbm_real    diag_flux_radius{0};

    // 6. Exportação VTK (.vti raw UInt64 — sem limite de 4 GB)
    int         export_freq_slices{200};
    int         export_freq_3d{0};
    bool        export_mach{true};
    bool        export_vorticity{false};
    std::string output_prefix{"output_3d/sim"};

    // 7. Fronteiras das 6 faces (0:x0, 1:x1, 2:y0, 3:y1, 4:z0, 5:z1) e Obstáculos
    BoundaryFaceConfig            faces[6];
    std::vector<ObstacleConfig3D> obstacles;
};

// ============================================================================
// CONSTRUTOR DE SimParams A PARTIR DE Simconfig (Pré-calcula todas as constantes!)
// ============================================================================
template <LatticeType Lattice>
inline SimParams build_sim_params(const Simconfig& cfg, const Grid3D<Lattice>& grid) {
    static_assert(Lattice::Q <= MAX_Q, "Lattice::Q excede MAX_Q!");

    constexpr lbm_real ZERO = static_cast<lbm_real>(0.0);
    constexpr lbm_real HALF = static_cast<lbm_real>(0.5);
    constexpr lbm_real ONE  = static_cast<lbm_real>(1.0);
    constexpr lbm_real INF_LEN = static_cast<lbm_real>(1.0e9);

    if (cfg.tau_BGK <= HALF) {
        throw std::invalid_argument("tau_BGK tem de ser estritamente superior a 0.5!");
    }

    SimParams p{};
    p.omega_bgk = ONE / cfg.tau_BGK;

    // Parâmetro mágico de Ginzburg Lambda = 1/4 se tau_TRT <= 0
    lbm_real tau_m = cfg.tau_TRT;
    if (tau_m <= ZERO) {
        tau_m = HALF + static_cast<lbm_real>(0.25) / (cfg.tau_BGK - HALF);
    }
    p.omega_trt = ONE / tau_m;

    for (int k = 0; k < Lattice::Q; ++k) {
        p.s_mrt[k] = cfg.s_mrt[k];
    }

    p.const_fx = cfg.const_fx;
    p.const_fy = cfg.const_fy;
    p.const_fz = cfg.const_fz;

    p.halo_x = Grid3D<Lattice>::HALO_X;
    p.halo_y = Grid3D<Lattice>::HALO_Y;
    p.halo_z = Grid3D<Lattice>::HALO_Z;

    p.x_min_mem = p.halo_x;
    p.x_max_mem = p.halo_x + cfg.nx - 1;
    p.y_min_mem = p.halo_y;
    p.y_max_mem = p.halo_y + cfg.ny - 1;
    p.z_min_mem = p.halo_z;
    p.z_max_mem = p.halo_z + cfg.nz - 1;

    p.cx_mem = cfg.center_x + static_cast<lbm_real>(p.halo_x);
    p.cy_mem = cfg.center_y + static_cast<lbm_real>(p.halo_y);
    p.cz_mem = cfg.center_z + static_cast<lbm_real>(p.halo_z);

    p.g_mass    = cfg.g_mass;
    p.eps2      = cfg.softening_eps * cfg.softening_eps;
    p.omega_z   = cfg.omega_z;
    p.omega_z2  = cfg.omega_z * cfg.omega_z;
    p.inv_1_om2 = ONE / (ONE + p.omega_z2);

    p.rho0 = cfg.rho0;
    for (int i = 0; i < 4; ++i) p.custom_p[i] = cfg.custom_force_params[i];

    // Esponjas analíticas das 6 faces (incluindo INLET / OUTLET para absorver reflexões!)
    for (int f = 0; f < 6; ++f) {
        const auto& fc = cfg.faces[f];
        if (fc.sponge_width > 0 && fc.sponge_sigma_max > 0.0f) {
            p.face_sp_w[f]     = static_cast<lbm_real>(fc.sponge_width);
            p.face_sp_inv_w[f] = ONE / p.face_sp_w[f];
            p.face_sp_sig[f]   = static_cast<lbm_real>(fc.sponge_sigma_max);
        } else {
            p.face_sp_w[f]     = ZERO;
            p.face_sp_inv_w[f] = ZERO;
            p.face_sp_sig[f]   = ZERO;
        }
        p.face_sp_rho[f] = fc.rho;
        p.face_sp_vx[f]  = fc.vx;
        p.face_sp_vy[f]  = fc.vy;
        p.face_sp_vz[f]  = fc.vz;
    }

    // Esponjas / sumidouros volumétricos internos (SPHERE, CYLINDER X/Y/Z, BOX)
    p.num_sponge_vols = 0;
    for (const auto& obs : cfg.obstacles) {
        if (obs.typeboundary != CellType::SPONGE) continue;

        if (obs.type == "FILE") {
            throw std::invalid_argument(
                "Ficheiros externos (FILE/RAW) não são suportados como SPONGE (use SPHERE, CYLINDER ou BOX).");
        }
        if (obs.sponge_sigma_max <= 0.0f) continue;

        if (p.num_sponge_vols >= MAX_SPONGE_VOLS) {
            throw std::runtime_error("Número de volumes SPONGE excede MAX_SPONGE_VOLS (" +
                                     std::to_string(MAX_SPONGE_VOLS) + ")!");
        }

        SpongeVolumeParams& sv = p.sponge_vols[p.num_sponge_vols++];
        sv.sigma_max = static_cast<lbm_real>(obs.sponge_sigma_max);
        sv.rho_ref   = obs.rho;
        sv.vx_ref    = obs.vx;
        sv.vy_ref    = obs.vy;
        sv.vz_ref    = obs.vz;
        sv.is_sink   = obs.is_sink ? 1 : 0;

        if (obs.format == "SPHERE") {
            if (obs.radius <= ZERO) {
                throw std::invalid_argument("SPHERE SPONGE exige radius > 0!");
            }
            sv.shape       = SpongeShape::SPHERE;
            sv.cx_mem      = obs.offset_x + static_cast<lbm_real>(p.halo_x);
            sv.cy_mem      = obs.offset_y + static_cast<lbm_real>(p.halo_y);
            sv.cz_mem      = obs.offset_z + static_cast<lbm_real>(p.halo_z);
            sv.radius2     = obs.radius * obs.radius;
            sv.inv_radius2 = ONE / sv.radius2;

        } else if (obs.format == "CYLINDER" || obs.format == "CYLINDER_X" ||
                   obs.format == "CYLINDER_Y" || obs.format == "CYLINDER_Z") {
            if (obs.radius <= ZERO) {
                throw std::invalid_argument("CYLINDER SPONGE exige radius > 0!");
            }
            sv.cx_mem      = obs.offset_x + static_cast<lbm_real>(p.halo_x);
            sv.cy_mem      = obs.offset_y + static_cast<lbm_real>(p.halo_y);
            sv.cz_mem      = obs.offset_z + static_cast<lbm_real>(p.halo_z);
            sv.radius2     = obs.radius * obs.radius;
            sv.inv_radius2 = ONE / sv.radius2;

            if (obs.format == "CYLINDER_X" || (obs.format == "CYLINDER" && (obs.axis == "X" || obs.axis == "x"))) {
                sv.shape = SpongeShape::CYLINDER_X;
                sv.hx    = (obs.obj_nx > 0) ? (HALF * static_cast<lbm_real>(obs.obj_nx)) : INF_LEN;
            } else if (obs.format == "CYLINDER_Y" || (obs.format == "CYLINDER" && (obs.axis == "Y" || obs.axis == "y"))) {
                sv.shape = SpongeShape::CYLINDER_Y;
                sv.hy    = (obs.obj_ny > 0) ? (HALF * static_cast<lbm_real>(obs.obj_ny)) : INF_LEN;
            } else if (obs.format == "CYLINDER_Z" || (obs.format == "CYLINDER" && (obs.axis == "Z" || obs.axis == "z"))) {
                sv.shape = SpongeShape::CYLINDER_Z;
                sv.hz    = (obs.obj_nz > 0) ? (HALF * static_cast<lbm_real>(obs.obj_nz)) : INF_LEN;
            } else {
                throw std::invalid_argument("Eixo inválido para CYLINDER SPONGE (use X, Y ou Z): " + obs.axis);
            }

        } else if (obs.format == "BOX") {
            if (obs.obj_nx <= 0 || obs.obj_ny <= 0 || obs.obj_nz <= 0) {
                throw std::invalid_argument("BOX SPONGE exige obj_nx, obj_ny e obj_nz > 0!");
            }
            sv.shape      = SpongeShape::BOX;
            // Centrado exatamente nos nós discretos [offset, offset + obj_n - 1]
            sv.cx_mem     = obs.offset_x + HALF * static_cast<lbm_real>(obs.obj_nx - 1) + static_cast<lbm_real>(p.halo_x);
            sv.cy_mem     = obs.offset_y + HALF * static_cast<lbm_real>(obs.obj_ny - 1) + static_cast<lbm_real>(p.halo_y);
            sv.cz_mem     = obs.offset_z + HALF * static_cast<lbm_real>(obs.obj_nz - 1) + static_cast<lbm_real>(p.halo_z);
            sv.hx         = HALF * static_cast<lbm_real>(obs.obj_nx);
            sv.hy         = HALF * static_cast<lbm_real>(obs.obj_ny);
            sv.hz         = HALF * static_cast<lbm_real>(obs.obj_nz);
            sv.inv_ramp_w = (obs.sponge_width > 0) ? (ONE / static_cast<lbm_real>(obs.sponge_width)) : ZERO;

        } else {
            throw std::invalid_argument("Formato SPONGE não suportado: " + obs.format);
        }
    }

    (void)grid;
    return p;
}

namespace Initializer {
    void load_config_from_json(const std::string& filename, Simconfig& cfg);

    template <LatticeType Lattice>
    void initialize(Grid3D<Lattice>& grid, Simconfig& cfg, SimParams& params);
}

#endif // CONFIG_INIT_HPP