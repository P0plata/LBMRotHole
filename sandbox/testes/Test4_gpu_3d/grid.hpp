#ifndef GRID3D_HPP
#define GRID3D_HPP

#include "types.hpp"
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

#ifdef __linux__
#include <sys/mman.h>
#endif

// ============================================================================
// CAMPO DE POPULAÇÕES GENÉRICO (D3Q7, D3Q13, D3Q19, D3Q27, D3Q41)
// 1 Única Grelha com Esoteric Twist (f0 + NUM_PAIRS positivos + NUM_PAIRS opostos)
// ============================================================================
template <LatticeType Lattice>
struct LatticeField {
    static constexpr size_t ALIGNMENT    = 64;
    static constexpr size_t NUM_PAIRS    = Lattice::NUM_PAIRS;
    static constexpr size_t TOTAL_PLANES = 1 + 2 * NUM_PAIRS;

    size_t plane_pitch{0}; // Em elementos lbm_real (64 bits!)

    lbm_real* __restrict__ f_raw_ptr{nullptr};
    lbm_real* __restrict__ f0_ptr{nullptr};    // 1 plano (repouso)
    lbm_real* __restrict__ f_pos_ptr{nullptr}; // NUM_PAIRS planos (direções 0 .. NUM_PAIRS-1)
    lbm_real* __restrict__ f_neg_ptr{nullptr}; // NUM_PAIRS planos (direções opostas)

    LatticeField() = default;
    ~LatticeField() { deallocate(); }

    LatticeField(const LatticeField&) = delete;
    LatticeField& operator=(const LatticeField&) = delete;

    void allocate(size_t pitch_elements) {
        deallocate();
        plane_pitch = pitch_elements;

        // plane_pitch é múltiplo de 16 -> total_bytes é sempre múltiplo de 64B (exigência do aligned_alloc)
        const size_t total_bytes = TOTAL_PLANES * plane_pitch * sizeof(lbm_real);
        f_raw_ptr = static_cast<lbm_real*>(std::aligned_alloc(ALIGNMENT, total_bytes));
        if (!f_raw_ptr) {
            throw std::bad_alloc();
        }
#ifdef __linux__
        madvise(f_raw_ptr, total_bytes, MADV_HUGEPAGE);
#endif
        f0_ptr    = f_raw_ptr;
        f_pos_ptr = f_raw_ptr + plane_pitch;
        f_neg_ptr = f_raw_ptr + (1 + NUM_PAIRS) * plane_pitch;
    }

    // Troca instantânea no fim de cada passo do Esoteric Twist (0 bytes movidos, elimina if (step % 2))
    inline void swap_halves() noexcept {
        std::swap(f_pos_ptr, f_neg_ptr);
    }

    void deallocate() noexcept {
        if (f_raw_ptr) {
            std::free(f_raw_ptr);
            f_raw_ptr = f0_ptr = f_pos_ptr = f_neg_ptr = nullptr;
        }
        plane_pitch = 0;
    }

    size_t memory_bytes() const noexcept {
        return f_raw_ptr ? (TOTAL_PLANES * plane_pitch * sizeof(lbm_real)) : 0;
    }
};

// ============================================================================
// AGRUPAMENTO DE BLOCOS 32x8x8 POR FLAGS DE TEMPO DE COMPILAÇÃO (HasSolid, HasSponge)
// ============================================================================
struct BlockBuckets {
    std::vector<Block3D> pure_fluid;       // HasSolid=false, HasSponge=false (100% branchless!)
    std::vector<Block3D> sponge_only;      // HasSolid=false, HasSponge=true  (esponjas fundidas!)
    std::vector<Block3D> solid_only;       // HasSolid=true,  HasSponge=false (paredes sólidas!)
    std::vector<Block3D> solid_and_sponge; // HasSolid=true,  HasSponge=true  (cantos mistos)

    bool empty() const noexcept {
        return pure_fluid.empty() && sponge_only.empty() &&
               solid_only.empty() && solid_and_sponge.empty();
    }

    size_t total_blocks() const noexcept {
        return pure_fluid.size() + sponge_only.size() +
               solid_only.size() + solid_and_sponge.size();
    }

    void clear() {
        pure_fluid.clear();
        sponge_only.clear();
        solid_only.clear();
        solid_and_sponge.clear();
    }

    void shrink_to_fit() {
        pure_fluid.shrink_to_fit();
        sponge_only.shrink_to_fit();
        solid_only.shrink_to_fit();
        solid_and_sponge.shrink_to_fit();
    }

    size_t memory_bytes() const noexcept {
        return (pure_fluid.capacity() + sponge_only.capacity() +
                solid_only.capacity() + solid_and_sponge.capacity()) * sizeof(Block3D);
    }
};

// ============================================================================
// GRELHA GEOMÉTRICA 3D + HALO ALINHADO + BLOCOS 32x8x8 + FRONTEIRAS SoA
// ============================================================================
template <LatticeType FluidLattice>
struct Grid3D {
    static_assert(FluidLattice::DIM == 3, "Grid3D exige uma rede 3D!");

    static constexpr size_t ALIGNMENT = 64;

    // Blocos uniformes 32x8x8: 32 em X (2x AVX-512 / 1 Warp CUDA), 8x8 em Y,Z (58 KB L1/L2, CUDA 32x8=256t)
    static constexpr int BLOCK_X = 32;
    static constexpr int BLOCK_Y = 8;
    static constexpr int BLOCK_Z = 8;

    // Halo automático em função da rede (1 para D3Q19/D3Q27, 3 para D3Q41; HALO_X sempre múltiplo de 16 -> 64B!)
    static constexpr int HALO_X = ((FluidLattice::HALO + 15) / 16) * 16;
    static constexpr int HALO_Y = FluidLattice::HALO;
    static constexpr int HALO_Z = FluidLattice::HALO;

    // Dimensões físicas reais do fluido
    int nx{0}, ny{0}, nz{0};

    // Dimensões em memória (incluindo Halo e Padding de alinhamento)
    int stride_x{0}, stride_y{0}, stride_z{0};

    size_t phys_cells{0};   // nx * ny * nz
    size_t alloc_cells{0};  // stride_x * stride_y * stride_z
    size_t plane_pitch{0};  // Múltiplo ímpar de 16 -> alinhado a 64B e livre de 4K Aliasing / L1 Conflicts

    // Mapa de geometria (mesmo layout padded das populações -> 1 só índice idx para tudo)
    CellType* __restrict__ flag_field_ptr{nullptr};

    // Campo de populações do fluido (D3Q19, D3Q27, D3Q41...)
    LatticeField<FluidLattice> fluid;

    // Blocos 32x8x8 pré-classificados (ordem Z-major para NUMA First-Touch)
    BlockBuckets outer_blocks; // Blocos exteriores -> outer_collision
    BlockBuckets inner_blocks; // Blocos perto do centro -> inner_collision

    // Listas esparsas de fronteira em SoA puro (esponjas agora são 100% analíticas fundidas!)
    WallLinkList     wall_links;   // Paredes retas (q=0.5) ou curvas (Bouzidi)
    OpenBoundaryList inlet_nodes;  // Entradas (Ladd Velocity Bounce-Back)
    OpenBoundaryList outlet_nodes; // Saídas   (Ginzburg Anti-Bounce-Back)

    double vtk_io_time_sec{0.0};

    Grid3D() = default;
    ~Grid3D() { deallocate(); }

    Grid3D(const Grid3D&) = delete;
    Grid3D& operator=(const Grid3D&) = delete;

    // Coordenada física (0..nx-1, 0..ny-1, 0..nz-1) -> índice linear em memória
    inline lbm_int idx_phys(int px, int py, int pz) const noexcept {
        return static_cast<lbm_int>(
            (static_cast<size_t>(pz + HALO_Z) * stride_y + (py + HALO_Y)) * stride_x + (px + HALO_X)
        );
    }

    // Coordenada em memória (HALO_X..HALO_X+nx-1, HALO_Y..HALO_Y+ny-1, HALO_Z..HALO_Z+nz-1) -> índice linear
    inline lbm_int idx_mem(int mx, int my, int mz) const noexcept {
        return static_cast<lbm_int>(
            (static_cast<size_t>(mz) * stride_y + my) * stride_x + mx
        );
    }

    void allocate_geometry(int x, int y, int z) {
        if (x <= 0 || y <= 0 || z <= 0) {
            throw std::invalid_argument("Dimensões 3D da grelha têm de ser > 0.");
        }
        deallocate();

        nx = x; ny = y; nz = z;
        phys_cells = static_cast<size_t>(nx) * ny * nz;

        // stride_x: [HALO_X à esquerda] + [nx reais] + [>= FluidLattice::HALO à direita], múltiplo de 16
        stride_x = ((nx + HALO_X + FluidLattice::HALO + 15) / 16) * 16;
        stride_y = ny + 2 * HALO_Y;
        stride_z = nz + 2 * HALO_Z;

        alloc_cells = static_cast<size_t>(stride_x) * stride_y * stride_z;

        if (alloc_cells >= static_cast<size_t>(UINT32_MAX)) {
            throw std::overflow_error("Grelha excede o limite de uint32_t (4.29G células). Altera lbm_int para uint64_t.");
        }

        // Múltiplo ÍMPAR de 16 elementos -> alinhado a 64B (128B em double) e coprimo com 64 sets L1 / 4KB!
        plane_pitch = ((alloc_cells + 15) / 16) * 16;
        if (((plane_pitch / 16) & 1ULL) == 0) {
            plane_pitch += 16;
        }

        // Alocar flag_field com HugePages e NUMA First-Touch paralelo por fatias Z
        const size_t flag_bytes = ((alloc_cells + ALIGNMENT - 1) / ALIGNMENT) * ALIGNMENT;
        flag_field_ptr = static_cast<CellType*>(std::aligned_alloc(ALIGNMENT, flag_bytes));
        if (!flag_field_ptr) {
            deallocate();
            throw std::bad_alloc();
        }
#ifdef __linux__
        madvise(flag_field_ptr, flag_bytes, MADV_HUGEPAGE);
#endif
        #pragma omp parallel for schedule(static)
        for (int mz = 0; mz < stride_z; ++mz) {
            for (int my = 0; my < stride_y; ++my) {
                const size_t row = (static_cast<size_t>(mz) * stride_y + my) * stride_x;
                for (int mx = 0; mx < stride_x; ++mx) {
                    flag_field_ptr[row + mx] = CellType::FLUID;
                }
            }
        }
        for (size_t i = alloc_cells; i < flag_bytes; ++i) {
            flag_field_ptr[i] = CellType::FLUID;
        }
    }

    void allocate_populations(size_t max_allowed_bytes = 0) {
        if (alloc_cells == 0) {
            throw std::logic_error("allocate_geometry() tem de ser chamado primeiro.");
        }
        const size_t needed_f_bytes = LatticeField<FluidLattice>::TOTAL_PLANES * plane_pitch * sizeof(lbm_real);
        const size_t projected = memory_usage_bytes() + needed_f_bytes;

        if (max_allowed_bytes > 0 && projected > max_allowed_bytes) {
            deallocate();
            throw std::runtime_error("Limite de memória excedido! Necessário: " +
                                     std::to_string(projected / (1024 * 1024)) + " MiB.");
        }
        fluid.allocate(plane_pitch);
    }

    void deallocate() noexcept {
        if (flag_field_ptr) {
            std::free(flag_field_ptr);
            flag_field_ptr = nullptr;
        }
        fluid.deallocate();
        outer_blocks.clear();
        inner_blocks.clear();
        wall_links.clear();
        inlet_nodes.clear();
        outlet_nodes.clear();
        nx = ny = nz = stride_x = stride_y = stride_z = 0;
        phys_cells = alloc_cells = plane_pitch = 0;
    }

    size_t memory_usage_bytes() const noexcept {
        size_t bytes = 0;
        if (flag_field_ptr) bytes += ((alloc_cells + ALIGNMENT - 1) / ALIGNMENT) * ALIGNMENT;
        bytes += fluid.memory_bytes();
        bytes += outer_blocks.memory_bytes();
        bytes += inner_blocks.memory_bytes();
        bytes += wall_links.memory_bytes();
        bytes += inlet_nodes.memory_bytes();
        bytes += outlet_nodes.memory_bytes();
        return bytes;
    }
};

#endif // GRID3D_HPP