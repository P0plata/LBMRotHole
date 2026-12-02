#ifndef LBMROTHOLE_TYPES
#define LBMROTHOLE_TYPES

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef __CUDACC__
    #define LBM_INLINE __host__ __device__ __forceinline__
#else
    #define LBM_INLINE __attribute__((always_inline)) inline
#endif

// ============================================================================
// TIPOS BASE E LIMITES DE CONFIGURAÇÃO
// ============================================================================
using lbm_real = float;    // Trocar para double apenas para auditoria de precisão FP64
using lbm_int  = uint32_t; // Até 4.29 mil milhões de células (~1600^3)

static constexpr int MAX_Q            = 41; // Suporta de D3Q7 até D3Q41
static constexpr int MAX_SPONGE_VOLS  = 4;  // Até 4 volumes esponja/sumidouro analíticos (inclui binários)
static constexpr int MAX_SPONGE_ZONES = 6 + MAX_SPONGE_VOLS; // 0..5 = faces, 6..9 = volumes internos

// ============================================================================
// ENUMS DO SOLVER 3D
// ============================================================================
enum class CellType : uint8_t {
    FLUID  = 0,
    SOLID  = 1,
    INLET  = 2,
    OUTLET = 3,
    SPONGE = 4
};

enum class CollisionType : uint8_t {
    BGK = 0,
    TRT = 1,
    MRT = 2
};

enum class BoundaryCondition : uint8_t {
    PERIODIC  = 0,
    DIRICHLET = 1,
    NEUMANN   = 2
};

enum class BlockZone : uint8_t {
    EMPTY_SOLID = 0, // 100% sólido -> ignorado (0 FLOPs)
    OUTER_FAST  = 1, // Zona exterior -> outer_collision
    INNER_HIGH  = 2  // Zona central  -> inner_collision
};

enum class ForceModel : uint8_t {
    NONE             = 0, // Sem forças (Onda de Corte, Bouzidi)
    CONSTANT         = 1, // Força constante (Validação Poiseuille 3D)
    GRAVITY_BONDI    = 2, // Newton 3D puro (Acreção de Bondi, omega_z = 0)
    GRAVITY_ROTATING = 3, // Newton 3D + Centrífuga + Coriolis implícito exato
    CUSTOM           = 4  // Função livre em custom_functions.hpp
};

enum class InitMode : uint8_t {
    UNIFORM        = 0, // Densidade rho0 e velocidade (ux0, uy0, uz0) uniformes
    SHEAR_WAVE     = 1, // Onda de corte analítica pura (Validação viscosidade 3D)
    ROTATING_TORUS = 2, // Toro 3D em equilíbrio inicial
    CUSTOM         = 3  // Função livre em custom_functions.cpp
};

enum class SpongeShape : uint8_t {
    SPHERE     = 0, // Esfera centrada em (cx,cy,cz) com raio R
    CYLINDER_X = 1, // Cilindro com eixo X, raio R, meia-altura hx
    CYLINDER_Y = 2, // Cilindro com eixo Y, raio R, meia-altura hy
    CYLINDER_Z = 3, // Cilindro com eixo Z, raio R, meia-altura hz
    BOX        = 4  // Caixa centrada em (cx,cy,cz) com meias-larguras (hx,hy,hz)
};

// ============================================================================
// C++20 CONCEPT: CONTRATO DE VALIDAÇÃO PARA QUALQUER REDE (D3Q7..D3Q41)
// ============================================================================
template <typename T>
concept LatticeType = requires {
    { T::DIM }          -> std::convertible_to<int>;
    { T::Q }            -> std::convertible_to<int>;
    { T::NUM_PAIRS }    -> std::convertible_to<int>;
    { T::Q_MOVING }     -> std::convertible_to<int>;
    { T::HALO }         -> std::convertible_to<int>;
    { T::w0 }           -> std::convertible_to<lbm_real>;
    { T::cs2 }          -> std::convertible_to<lbm_real>;
    { T::inv_cs2 }      -> std::convertible_to<lbm_real>;
    { T::inv_cs4 }      -> std::convertible_to<lbm_real>;
    { T::inv_2cs4 }     -> std::convertible_to<lbm_real>;
    { T::half_inv_cs2 } -> std::convertible_to<lbm_real>;
    { T::cx[0] }        -> std::convertible_to<int>;
    { T::cy[0] }        -> std::convertible_to<int>;
    { T::cz[0] }        -> std::convertible_to<int>;
    { T::cxr[0] }       -> std::convertible_to<lbm_real>;
    { T::cyr[0] }       -> std::convertible_to<lbm_real>;
    { T::czr[0] }       -> std::convertible_to<lbm_real>;
    { T::opp[0] }       -> std::convertible_to<int>;
    { T::w[0] }         -> std::convertible_to<lbm_real>;
};

// ============================================================================
// BLOCO UNIFORME 32x8x8 (Metadados — 16 bytes exatos)
// ============================================================================
struct Block3D {
    uint16_t  x0;    // Coordenada inicial EM MEMÓRIA (já inclui HALO_X/Y/Z)
    uint16_t  y0;
    uint16_t  z0;
    uint16_t  sx;    // Largura efetiva (32 em blocos cheios)
    uint16_t  sy;    // Altura efetiva  (8  em blocos cheios)
    uint16_t  sz;    // Profundidade    (8  em blocos cheios)
    BlockZone zone;  // OUTER_FAST ou INNER_HIGH
    uint8_t   flags; // bit 0: has_solid, bit 1: has_sponge
    uint8_t   _pad[2];
};

static_assert(sizeof(Block3D) == 16, "Block3D deve ocupar exatamente 16 bytes!");

// ============================================================================
// LISTAS DE FRONTEIRA EM SoA PURO (Paredes Bouzidi e Fronteiras Abertas)
// ============================================================================

// 1. Paredes / Bouzidi (14 Bytes/link)
struct WallLinkList {
    std::vector<lbm_int> fluid_idx;   // Célula fluida x_f (índice no array com halo)
    std::vector<lbm_int> neighbor_f;  // Célula fluida atrás x_ff (para Bouzidi q < 0.5)
    std::vector<float>   q_frac;      // Distância fracionária à parede curva (0.5 = half-way)
    std::vector<uint8_t> dir;         // Direção que sai do fluido para a parede
    std::vector<uint8_t> opp_dir;     // Direção oposta que regressa ao fluido

    void push_back(lbm_int xf, lbm_int xff, uint8_t d, uint8_t d_opp, float q) {
        fluid_idx.push_back(xf);
        neighbor_f.push_back(xff);
        q_frac.push_back(q);
        dir.push_back(d);
        opp_dir.push_back(d_opp);
    }

    size_t size() const noexcept { return fluid_idx.size(); }
    bool   empty() const noexcept { return fluid_idx.empty(); }
    void clear() { fluid_idx.clear(); neighbor_f.clear(); q_frac.clear(); dir.clear(); opp_dir.clear(); }
    void shrink_to_fit() {
        fluid_idx.shrink_to_fit(); neighbor_f.shrink_to_fit(); q_frac.shrink_to_fit();
        dir.shrink_to_fit(); opp_dir.shrink_to_fit();
    }
    size_t memory_bytes() const noexcept {
        return (fluid_idx.capacity() + neighbor_f.capacity()) * sizeof(lbm_int)
             + q_frac.capacity() * sizeof(float)
             + (dir.capacity() + opp_dir.capacity()) * sizeof(uint8_t);
    }
};

// 2. Fronteiras Abertas 3D (Ladd INLET / Ginzburg OUTLET em SoA — 23 Bytes/nó)
struct OpenBoundaryList {
    std::vector<lbm_int>  idx;
    std::vector<lbm_real> rho;  // Densidade alvo (OUTLET) ou rho0 (INLET)
    std::vector<lbm_real> vx;   // Velocidade alvo (INLET)
    std::vector<lbm_real> vy;
    std::vector<lbm_real> vz;
    std::vector<int8_t>   nx;   // Normal interior COM SINAL (-1, 0, +1)
    std::vector<int8_t>   ny;
    std::vector<int8_t>   nz;

    void push_back(lbm_int i, lbm_real r, lbm_real x, lbm_real y, lbm_real z,
                   int8_t norm_x, int8_t norm_y, int8_t norm_z) {
        idx.push_back(i); rho.push_back(r);
        vx.push_back(x); vy.push_back(y); vz.push_back(z);
        nx.push_back(norm_x); ny.push_back(norm_y); nz.push_back(norm_z);
    }

    size_t size() const noexcept { return idx.size(); }
    bool   empty() const noexcept { return idx.empty(); }
    void clear() { idx.clear(); rho.clear(); vx.clear(); vy.clear(); vz.clear(); nx.clear(); ny.clear(); nz.clear(); }
    void shrink_to_fit() {
        idx.shrink_to_fit(); rho.shrink_to_fit(); vx.shrink_to_fit(); vy.shrink_to_fit(); vz.shrink_to_fit();
        nx.shrink_to_fit(); ny.shrink_to_fit(); nz.shrink_to_fit();
    }
    size_t memory_bytes() const noexcept {
        return idx.capacity() * sizeof(lbm_int)
             + (rho.capacity() + vx.capacity() + vy.capacity() + vz.capacity()) * sizeof(lbm_real)
             + (nx.capacity() + ny.capacity() + nz.capacity()) * sizeof(int8_t);
    }
};

// ============================================================================
// VOLUME ESPONJA / SUMIDOURO ANALÍTICO (SPHERE, CYLINDER X/Y/Z, BOX)
// ============================================================================
struct SpongeVolumeParams {
    lbm_real    cx_mem{0}, cy_mem{0}, cz_mem{0}; // Centro já em coordenadas de memória (+HALO)
    lbm_real    radius2{0};                      // R^2 (para SPHERE e CYLINDER_X/Y/Z)
    lbm_real    inv_radius2{0};                  // 1 / R^2 (pré-calculado -> zero divisão!)
    lbm_real    hx{0}, hy{0}, hz{0};             // Meias-extensões (BOX e comprimento axial do CYLINDER)
    lbm_real    inv_ramp_w{0};                   // 1 / sponge_width para rampa suave em BOX (0 = plano/constante)
    lbm_real    sigma_max{0};                    // Amortecimento máximo
    lbm_real    rho_ref{static_cast<lbm_real>(1.0)};
    lbm_real    vx_ref{0}, vy_ref{0}, vz_ref{0};
    SpongeShape shape{SpongeShape::SPHERE};
    uint8_t     is_sink{0};                      // 1 = entra na medição dM/dt de Bondi, 0 = esponja normal
    uint8_t     _pad[2]{0, 0};
};

// ============================================================================
// PARÂMETROS QUENTES DO SOLVER (POD puro -> Cache L1 no CPU / Constant Mem CUDA)
// ============================================================================
struct SimParams {
    // 1. Taxas de relaxamento pré-calculadas (zero divisões no loop!)
    lbm_real omega_bgk{static_cast<lbm_real>(1.0)};
    lbm_real omega_trt{static_cast<lbm_real>(1.0)};
    lbm_real s_mrt[MAX_Q]{};

    // 2. Força constante (Poiseuille 3D)
    lbm_real const_fx{0}, const_fy{0}, const_fz{0};

    // 3. Gravidade Newtoniana + Referencial Rotativo (Centrífuga & Coriolis)
    lbm_real cx_mem{0}, cy_mem{0}, cz_mem{0}; // Centro principal já em memória (+HALO)
    lbm_real g_mass{0};
    lbm_real eps2{static_cast<lbm_real>(25.0)};
    lbm_real omega_z{0};
    lbm_real omega_z2{0};
    lbm_real inv_1_om2{static_cast<lbm_real>(1.0)};

    // 4. Referência fluida, parâmetros custom e limites do domínio real em memória
    lbm_real rho0{static_cast<lbm_real>(1.0)};
    lbm_real custom_p[4]{0, 0, 0, 0};
    int      halo_x{16}, halo_y{1}, halo_z{1};
    int      x_min_mem{0}, x_max_mem{0};
    int      y_min_mem{0}, y_max_mem{0};
    int      z_min_mem{0}, z_max_mem{0};

    // 5. Esponjas analíticas fundidas nas 6 faces (0:x0, 1:x1, 2:y0, 3:y1, 4:z0, 5:z1)
    lbm_real face_sp_w[6]{0, 0, 0, 0, 0, 0};
    lbm_real face_sp_inv_w[6]{0, 0, 0, 0, 0, 0}; // 1 / w_f (0 se face sem esponja)
    lbm_real face_sp_sig[6]{0, 0, 0, 0, 0, 0};
    lbm_real face_sp_rho[6]{1, 1, 1, 1, 1, 1};
    lbm_real face_sp_vx[6]{0, 0, 0, 0, 0, 0};
    lbm_real face_sp_vy[6]{0, 0, 0, 0, 0, 0};
    lbm_real face_sp_vz[6]{0, 0, 0, 0, 0, 0};

    // 6. Volumes esponja / sumidouros internos analíticos fundidos (até MAX_SPONGE_VOLS = 4)
    int                num_sponge_vols{0};
    SpongeVolumeParams sponge_vols[MAX_SPONGE_VOLS]{};
};

static_assert(std::is_trivially_copyable_v<SimParams>, "SimParams tem de ser POD para CUDA!");

// ============================================================================
// UNROLL EM TEMPO DE COMPILAÇÃO (Substitui escrita manual de direções do 2D)
// ============================================================================
template <typename Fn, size_t... Is>
LBM_INLINE void unroll_impl(Fn&& fn, std::index_sequence<Is...>) noexcept {
    (fn(std::integral_constant<size_t, Is>{}), ...);
}

template <size_t N, typename Fn>
LBM_INLINE void unroll_for(Fn&& fn) noexcept {
    unroll_impl(std::forward<Fn>(fn), std::make_index_sequence<N>{});
}

#endif // LBMROTHOLE_TYPES