// Multi-target x86-64 F16 GEMM + Tiled FlashAttention kernels.
// Compiled separately per ISA tier (no LTO) and dispatched at runtime via CPUID + XGETBV in amx-fp16.cpp:
//   GGML_AMX_MODE == 0 : AVX-512F FP32 BLIS GEMM + FlashAttention (vfmadd231ps, e.g. AMD Zen 4/5, Intel Skylake-X/Ice Lake)
//   GGML_AMX_MODE == 1 : Intel AMX-BF16 3-term Ozaki GEMM (tdpbf16ps, 4th/5th-gen Xeon, FP16-weight fidelity)
//   GGML_AMX_MODE == 2 : Intel AMX-FP16 GEMM + FlashAttention (tdpfp16ps, 6th-gen Xeon)

#ifndef GGML_AMX_MODE
#error "GGML_AMX_MODE must be defined (0=AVX512F, 1=AMX_BF16, 2=AMX_FP16)"
#endif

#include "amx-fp16.h"
#include "vec.h"
#if GGML_AMX_MODE == 0
#define GGML_BLIS_ENABLE_FA
#include "blis-f16.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstring>

#if GGML_AMX_MODE == 0

bool ggml_avx512f_sgemm_f16_f32(
        const struct ggml_compute_params * params,
        int64_t m, int64_t n, int64_t k,
        const ggml_fp16_t * A, int64_t lda,
        const float * B, int64_t ldb,
        float * C, int64_t ldc) {
    return ggml_blis_sgemm_f16_f32(params, m, n, k, A, lda, B, ldb, C, ldc);
}

bool ggml_avx512f_flash_attn_ext_tiled(struct ggml_tensor * dst, int ir0, int ir1) {
    return ggml_blis_flash_attn_ext_tiled(dst, ir0, ir1);
}

#else // GGML_AMX_MODE == 1 (AMX-BF16 3-term Ozaki) or 2 (AMX-FP16)

#if GGML_AMX_MODE == 2
#define GGML_AMX_SGEMM_FN ggml_amx_fp16_sgemm_f16_f32
#define GGML_AMX_FA_FN    ggml_amx_fp16_flash_attn_ext_tiled
#elif GGML_AMX_MODE == 1
#define GGML_AMX_SGEMM_FN ggml_amx_bf16_sgemm_f16_f32
#else
#error "Unknown GGML_AMX_MODE"
#endif

namespace {

struct ggml_amx_scope {
    ggml_amx_scope() {
        alignas(64) uint8_t cfg[64] = { 1 };
        for (int t = 0; t < 8; ++t) {
            cfg[16 + 2 * t] = 64;
            cfg[48 + t]     = 16;
        }
        _tile_loadconfig(cfg);
    }
    ~ggml_amx_scope() {
        _tile_release();
    }
};

using ggml_amx_buf = ggml_aligned_buf<uint16_t>;

template <typename T>
static inline const T * amx_row32(const T * src, int64_t kr, T buf[32]) {
    if (kr == 32) {
        return src;
    }
    std::memset(buf, 0, 32 * sizeof(T));
    std::memcpy(buf, src, size_t(kr) * sizeof(T));
    return buf;
}

static inline void ggml_amx_transpose_u32_8x8(
        const uint16_t * src, int64_t sstride_u16, uint32_t * dst, int64_t dstride_u32) {
    __m256 r[8];
    for (int i = 0; i < 8; ++i) {
        r[i] = _mm256_castsi256_ps(_mm256_loadu_si256((const __m256i *)(src + i * sstride_u16)));
    }
    ggml_transpose_8x8_f32(r, (float *)dst, dstride_u32);
}

static inline void ggml_amx_transpose_16x16_u32(const uint16_t * src, int64_t sstride_u16, uint32_t * dst) {
    ggml_amx_transpose_u32_8x8(src,                        sstride_u16, dst,           16);
    ggml_amx_transpose_u32_8x8(src + 16,                   sstride_u16, dst + 128,     16);
    ggml_amx_transpose_u32_8x8(src + 8 * sstride_u16,      sstride_u16, dst + 8,       16);
    ggml_amx_transpose_u32_8x8(src + 8 * sstride_u16 + 16, sstride_u16, dst + 128 + 8, 16);
}

#if GGML_AMX_MODE == 2
static inline void ggml_amx_store_2x16(uint16_t * dst, __m512 lo, __m512 hi) {
    _mm256_storeu_si256((__m256i *)(dst +  0), _mm512_cvtps_ph(lo, _MM_FROUND_TO_NEAREST_INT));
    _mm256_storeu_si256((__m256i *)(dst + 16), _mm512_cvtps_ph(hi, _MM_FROUND_TO_NEAREST_INT));
}

static inline __m256i ggml_amx_cvt_f32_16(const float * src) {
    return _mm512_cvtps_ph(_mm512_loadu_ps(src), _MM_FROUND_TO_NEAREST_INT);
}

static inline void ggml_amx_cvt_f32_32(const float * src, uint16_t * dst) {
    ggml_amx_store_2x16(dst, _mm512_loadu_ps(src), _mm512_loadu_ps(src + 16));
}
#else
// Split 32 floats into hi + lo BF16 pairs: hi = bf16(v), lo = bf16(v - f32(hi)).
// Exact for all finite FP16 inputs (10 mantissa bits < 7 + 7 = 14) and 14-bit accurate for FP32.
static inline void ggml_amx_split_bf16_2x16(uint16_t * dst_hi, uint16_t * dst_lo, __m512 lo_f, __m512 hi_f) {
    const __m512bh bh_hi = _mm512_cvtne2ps_pbh(hi_f, lo_f);
    std::memcpy(dst_hi, &bh_hi, sizeof(bh_hi));
    const __m512i raw = _mm512_loadu_si512((const __m512i *) dst_hi);
    const __m512 lo_rec = _mm512_castsi512_ps(_mm512_slli_epi32(_mm512_cvtepu16_epi32(_mm512_castsi512_si256(raw)), 16));
    const __m512 hi_rec = _mm512_castsi512_ps(_mm512_slli_epi32(_mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(raw, 1)), 16));
    const __m512bh bh_lo = _mm512_cvtne2ps_pbh(_mm512_sub_ps(hi_f, hi_rec), _mm512_sub_ps(lo_f, lo_rec));
    std::memcpy(dst_lo, &bh_lo, sizeof(bh_lo));
}
#endif

// 32x32 AMX tile GEMM: C[32][32] (+)= L[2 tiles x n_kt] * R[2 tiles x n_kt]
static inline void ggml_amx_gemm_32x32(
        float * c, int64_t ldc,
        const uint16_t * l0, const uint16_t * l1, int64_t l_step,
        const uint16_t * r0, const uint16_t * r1, int64_t r_step,
        int64_t n_kt, bool acc, bool has_r1 = true, bool has_l1 = true) {
    const int64_t cs = ldc * (int64_t)sizeof(float);
    if (acc) {
        _tile_loadd(0, c, cs);
        if (has_r1) { _tile_loadd(1, c + 16, cs); }
        if (has_l1) { _tile_loadd(2, c + 16 * ldc, cs); }
        if (has_l1 && has_r1) { _tile_loadd(3, c + 16 * ldc + 16, cs); }
    } else {
        _tile_zero(0);
        if (has_r1) { _tile_zero(1); }
        if (has_l1) { _tile_zero(2); }
        if (has_l1 && has_r1) { _tile_zero(3); }
    }
#if GGML_AMX_MODE == 2
    for (int64_t kt = 0; kt < n_kt; ++kt) {
        _tile_loadd(4, l0 + kt * l_step, 64);
        _tile_loadd(6, r0 + kt * r_step, 64);
        _tile_dpfp16ps(0, 4, 6);
        if (has_r1) { _tile_loadd(7, r1 + kt * r_step, 64); _tile_dpfp16ps(1, 4, 7); }
        if (has_l1) { _tile_loadd(5, l1 + kt * l_step, 64); _tile_dpfp16ps(2, 5, 6); if (has_r1) { _tile_dpfp16ps(3, 5, 7); } }
    }
#else
    // 3-term Ozaki BF16: L_lo*R_hi + L_hi*R_hi + L_hi*R_lo (reuses R_hi and L_hi in tile regs)
    for (int64_t kt = 0; kt < n_kt; ++kt) {
        const uint16_t * l0_hi = l0 + kt * l_step, * l0_lo = l0_hi + 512;
        const uint16_t * l1_hi = l1 + kt * l_step, * l1_lo = l1_hi + 512;
        const uint16_t * r0_hi = r0 + kt * r_step, * r0_lo = r0_hi + 512;
        const uint16_t * r1_hi = r1 + kt * r_step, * r1_lo = r1_hi + 512;

        _tile_loadd(4, l0_lo, 64);
        _tile_loadd(6, r0_hi, 64);
        _tile_dpbf16ps(0, 4, 6);
        if (has_r1) { _tile_loadd(7, r1_hi, 64); _tile_dpbf16ps(1, 4, 7); }
        if (has_l1) { _tile_loadd(5, l1_lo, 64); _tile_dpbf16ps(2, 5, 6); if (has_r1) { _tile_dpbf16ps(3, 5, 7); } }

        _tile_loadd(4, l0_hi, 64);
        _tile_dpbf16ps(0, 4, 6);
        if (has_r1) { _tile_dpbf16ps(1, 4, 7); }
        if (has_l1) { _tile_loadd(5, l1_hi, 64); _tile_dpbf16ps(2, 5, 6); if (has_r1) { _tile_dpbf16ps(3, 5, 7); } }

        _tile_loadd(6, r0_lo, 64);
        _tile_dpbf16ps(0, 4, 6);
        if (has_l1) { _tile_dpbf16ps(2, 5, 6); }
        if (has_r1) { _tile_loadd(7, r1_lo, 64); _tile_dpbf16ps(1, 4, 7); if (has_l1) { _tile_dpbf16ps(3, 5, 7); } }
    }
#endif
    _tile_stored(0, c, cs);
    if (has_r1) { _tile_stored(1, c + 16, cs); }
    if (has_l1) { _tile_stored(2, c + 16 * ldc, cs); }
    if (has_l1 && has_r1) { _tile_stored(3, c + 16 * ldc + 16, cs); }
}

static constexpr int AMX_MC = 256, AMX_NC = 1024, AMX_KC = 512;
static constexpr int AMX_TILE_U16 = (GGML_AMX_MODE == 1) ? 1024 : 512;

static void amx_pack_b(int64_t nc, int64_t kc, const float * B, int64_t ldb, uint16_t * packB) {
    const int64_t n_kt = (kc + 31) / 32, n_jt = (nc + 15) / 16;
    alignas(64) float fbuf[32];
    for (int64_t jt = 0; jt < n_jt; ++jt) {
        const int64_t j0 = jt * 16, nr = std::min<int64_t>(16, nc - j0);
        for (int64_t kt = 0; kt < n_kt; ++kt) {
            const int64_t k0 = kt * 32, kr = std::min<int64_t>(32, kc - k0);
            uint16_t * dst = packB + (jt * n_kt + kt) * AMX_TILE_U16;
            for (int64_t r = 0; r < nr; ++r) {
                const float * fp = amx_row32(B + (j0 + r) * ldb + k0, kr, fbuf);
#if GGML_AMX_MODE == 2
                ggml_amx_cvt_f32_32(fp, dst + r * 32);
#else
                ggml_amx_split_bf16_2x16(dst + r * 32, dst + 512 + r * 32, _mm512_loadu_ps(fp), _mm512_loadu_ps(fp + 16));
#endif
            }
            if (nr < 16) {
                std::memset(dst + nr * 32, 0, size_t(16 - nr) * 32 * sizeof(uint16_t));
#if GGML_AMX_MODE == 1
                std::memset(dst + 512 + nr * 32, 0, size_t(16 - nr) * 32 * sizeof(uint16_t));
#endif
            }
        }
    }
}

static void amx_pack_a(int64_t mc, int64_t kc, const ggml_fp16_t * A, int64_t lda, uint16_t * packA) {
    const int64_t n_kt = (kc + 31) / 32, n_it = (mc + 15) / 16;
    alignas(64) uint16_t tmp[16][32];
#if GGML_AMX_MODE == 1
    alignas(64) uint16_t tmp_lo[16][32];
    alignas(64) ggml_fp16_t hbuf[32];
#endif
    for (int64_t it = 0; it < n_it; ++it) {
        const int64_t i0 = it * 16, mr = std::min<int64_t>(16, mc - i0);
        for (int64_t kt = 0; kt < n_kt; ++kt) {
            const int64_t k0 = kt * 32, kr = std::min<int64_t>(32, kc - k0);
            uint32_t * dst32 = (uint32_t *)(packA + (it * n_kt + kt) * AMX_TILE_U16);
#if GGML_AMX_MODE == 2
            if (mr == 16 && kr == 32) {
                ggml_amx_transpose_16x16_u32((const uint16_t *)(A + i0 * lda + k0), lda, dst32);
                continue;
            }
            std::memset(tmp, 0, sizeof(tmp));
            for (int64_t r = 0; r < mr; ++r) {
                std::memcpy(tmp[r], A + (i0 + r) * lda + k0, size_t(kr) * sizeof(uint16_t));
            }
            ggml_amx_transpose_16x16_u32(&tmp[0][0], 32, dst32);
#else
            for (int64_t r = 0; r < mr; ++r) {
                const ggml_fp16_t * hp = amx_row32(A + (i0 + r) * lda + k0, kr, hbuf);
                ggml_amx_split_bf16_2x16(tmp[r], tmp_lo[r],
                    _mm512_cvtph_ps(_mm256_loadu_si256((const __m256i *)(hp +  0))),
                    _mm512_cvtph_ps(_mm256_loadu_si256((const __m256i *)(hp + 16))));
            }
            if (mr < 16) {
                std::memset(tmp[mr],    0, size_t(16 - mr) * 32 * sizeof(uint16_t));
                std::memset(tmp_lo[mr], 0, size_t(16 - mr) * 32 * sizeof(uint16_t));
            }
            ggml_amx_transpose_16x16_u32(&tmp[0][0],    32, dst32);
            ggml_amx_transpose_16x16_u32(&tmp_lo[0][0], 32, dst32 + 256);
#endif
        }
    }
}

} // namespace

bool GGML_AMX_SGEMM_FN(
        const struct ggml_compute_params * params,
        int64_t m, int64_t n, int64_t k,
        const ggml_fp16_t * A, int64_t lda,
        const float * B, int64_t ldb,
        float * C, int64_t ldc) {
    if (m < 1 || n < 16 || k < 32) {
        return false;
    }
    int64_t m0, m1, n0, n1;
    ggml_split_2d_strips(m, n, 32, 32, params->ith, params->nth, m0, m1, n0, n1);
    if (m0 >= m1 || n0 >= n1) {
        return true;
    }

    ggml_amx_scope amx_guard;
    thread_local ggml_amx_buf slab;
    const size_t mc_cap = (size_t)std::min<int64_t>(AMX_MC, ((m1 - m0 + 15) / 16) * 16);
    const size_t nc_cap = (size_t)std::min<int64_t>(AMX_NC, ((n1 - n0 + 15) / 16) * 16);
    const size_t scale_u16 = (size_t)(AMX_TILE_U16 / 512);
    uint16_t * packA = slab.ensure((mc_cap + nc_cap) * AMX_KC * scale_u16);
    uint16_t * packB = packA + mc_cap * AMX_KC * scale_u16;
    alignas(64) float tmp[32][32];

    for (int64_t jc = n0; jc < n1; jc += AMX_NC) {
        const int64_t nc = std::min<int64_t>(AMX_NC, n1 - jc), n_jt = (nc + 15) / 16;
        for (int64_t pc = 0; pc < k; pc += AMX_KC) {
            const int64_t kc = std::min<int64_t>(AMX_KC, k - pc), n_kt = (kc + 31) / 32;
            amx_pack_b(nc, kc, B + jc * ldb + pc, ldb, packB);
            for (int64_t ic = m0; ic < m1; ic += AMX_MC) {
                const int64_t mc = std::min<int64_t>(AMX_MC, m1 - ic), n_it = (mc + 15) / 16;
                amx_pack_a(mc, kc, A + ic * lda + pc, lda, packA);
                for (int64_t jt = 0; jt < n_jt; jt += 2) {
                    const int64_t jr = jt * 16, nr = std::min<int64_t>(32, nc - jr);
                    const bool has_j1 = (jt + 1 < n_jt);
                    const uint16_t * bp0 = packB + jt * n_kt * AMX_TILE_U16;
                    const uint16_t * bp1 = has_j1 ? (bp0 + n_kt * AMX_TILE_U16) : bp0;
                    for (int64_t it = 0; it < n_it; it += 2) {
                        const int64_t ir = it * 16, mr = std::min<int64_t>(32, mc - ir);
                        const bool has_i1 = (it + 1 < n_it);
                        const uint16_t * ap0 = packA + it * n_kt * AMX_TILE_U16;
                        const uint16_t * ap1 = has_i1 ? (ap0 + n_kt * AMX_TILE_U16) : ap0;
                        float * c_ptr = C + (jc + jr) * ldc + (ic + ir);
                        if (mr == 32 && nr == 32) {
                            ggml_amx_gemm_32x32(c_ptr, ldc, bp0, bp1, AMX_TILE_U16, ap0, ap1, AMX_TILE_U16, n_kt, pc > 0);
                        } else {
                            if (pc > 0) {
                                std::memset(tmp, 0, sizeof(tmp));
                                for (int64_t j = 0; j < nr; ++j) {
                                    std::memcpy(tmp[j], c_ptr + j * ldc, size_t(mr) * sizeof(float));
                                }
                            }
                            ggml_amx_gemm_32x32(&tmp[0][0], 32, bp0, bp1, AMX_TILE_U16, ap0, ap1, AMX_TILE_U16, n_kt, pc > 0, has_i1, has_j1);
                            for (int64_t j = 0; j < nr; ++j) {
                                std::memcpy(c_ptr + j * ldc, tmp[j], size_t(mr) * sizeof(float));
                            }
                        }
                    }
                }
            }
        }
    }
    return true;
}

#if GGML_AMX_MODE == 2
bool GGML_AMX_FA_FN(struct ggml_tensor * dst, int ir0, int ir1) {
    const ggml_tensor * q = dst->src[0], * k = dst->src[1], * v = dst->src[2], * mask = dst->src[3];
    const float scale = ggml_get_op_params_f32(dst, 0);
    const float max_bias = ggml_get_op_params_f32(dst, 1);
    const float logit_softcap = ggml_get_op_params_f32(dst, 2);

    const int64_t DK = k->ne[0], DV = v->ne[0];
    if (q->type != GGML_TYPE_F32 || k->type != GGML_TYPE_F32 || v->type != GGML_TYPE_F32 || dst->type != GGML_TYPE_F32 ||
            (mask != nullptr && mask->type != GGML_TYPE_F16) ||
            max_bias != 0.0f || logit_softcap != 0.0f || dst->src[4] != nullptr ||
            DK <= 0 || DV <= 0 || (DK % 32) != 0 || (DV % 32) != 0 || DK > 256 || DV > 256) {
        return false;
    }

    const int64_t neq1 = q->ne[1], neq2 = q->ne[2], nek1 = k->ne[1];
    const int64_t rk2 = neq2 / k->ne[2], rk3 = q->ne[3] / k->ne[3];
    const int64_t rv2 = neq2 / v->ne[2], rv3 = q->ne[3] / v->ne[3];
    const int32_t sw = ggml_get_op_params_i32(dst, 5);

    ggml_amx_scope amx_guard;
    static constexpr int QT = 64, KVT = 64;
    const int n_dk = (int)(DK / 32), n_dv = (int)(DV / 16);
    const int64_t n_kv_blocks = (nek1 + KVT - 1) / KVT;
    const size_t k_blk_u16 = size_t(4) * n_dk * 512, v_blk_u16 = size_t(2) * n_dv * 512;
    const size_t q_u16 = size_t(4) * n_dk * 512, p_u16 = 4 * 2 * 512;
    const size_t kq_u16 = size_t(QT * KVT) * 2, vkq_u16 = size_t(QT * DV) * 2;

    thread_local ggml_amx_buf work_buf;
    uint16_t * base    = work_buf.ensure(q_u16 + p_u16 + kq_u16 + vkq_u16 + size_t(n_kv_blocks) * (k_blk_u16 + v_blk_u16));
    uint16_t * Q_tiles = base;
    uint16_t * P_tiles = Q_tiles + q_u16;
    float    * KQ      = (float *)(P_tiles + p_u16);
    float    * VKQ32   = KQ + QT * KVT;
    uint16_t * K_all   = (uint16_t *)(VKQ32 + QT * DV);
    uint16_t * V_all   = K_all + size_t(n_kv_blocks) * k_blk_u16;
    alignas(64) uint16_t k_tmp[16][32];

    const __m512 v_scale = _mm512_set1_ps(scale), v_ninf = _mm512_set1_ps(-INFINITY);
    ggml_fa_kv_cache k_cache, v_cache;

    for (int ir = ir0; ir < ir1; ) {
        const int iq3 = ir / (neq2 * neq1), iq2 = (ir - iq3 * neq2 * neq1) / neq1, iq1 = ir - iq3 * neq2 * neq1 - iq2 * neq1;
        const int tile_rows = std::min(QT, std::min((int)(ir1 - ir), (int)(neq1 - iq1)));
        const int head_end  = std::min((int)neq1, iq1 + (int)(ir1 - ir));
        const int ik3 = iq3 / rk3, ik2 = iq2 / rk2, iv3 = iq3 / rv3, iv2 = iq2 / rv2;

        const int64_t blk_lo = sw > 0 ? std::max<int64_t>(0, (int64_t)iq1 - sw) / KVT : 0;
        const int64_t blk_hi = sw > 0 ? (std::min<int64_t>(nek1, (int64_t)(head_end - 1) + sw + 1) + KVT - 1) / KVT : n_kv_blocks;

        if (k_cache.miss(ik3, ik2, blk_lo, blk_hi)) {
            for (int64_t blk = blk_lo; blk < blk_hi; ++blk) {
                const int64_t ic = blk * KVT;
                const int kv_tile = (int)std::min<int64_t>(KVT, nek1 - ic);
                for (int kb = 0; kb < 4; ++kb) {
                    for (int kt = 0; kt < n_dk; ++kt) {
                        for (int r = 0; r < 16; ++r) {
                            const int tk = kb * 16 + r;
                            if (tk < kv_tile) {
                                ggml_amx_cvt_f32_32(ggml_fa_f32_row(k, ic + tk, ik2, ik3) + kt * 32, k_tmp[r]);
                            } else {
                                std::memset(k_tmp[r], 0, 64);
                            }
                        }
                        ggml_amx_transpose_16x16_u32(&k_tmp[0][0], 32, (uint32_t *)(K_all + blk * k_blk_u16 + (kb * n_dk + kt) * 512));
                    }
                }
            }
        }
        if (v_cache.miss(iv3, iv2, blk_lo, blk_hi)) {
            for (int64_t blk = blk_lo; blk < blk_hi; ++blk) {
                const int64_t ic = blk * KVT;
                const int kv_tile = (int)std::min<int64_t>(KVT, nek1 - ic);
                auto load_v16 = [&](int tk, int dt) {
                    return tk < kv_tile ? ggml_amx_cvt_f32_16(ggml_fa_f32_row(v, ic + tk, iv2, iv3) + dt * 16) : _mm256_setzero_si256();
                };
                for (int kb = 0; kb < 2; ++kb) {
                    for (int dt = 0; dt < n_dv; ++dt) {
                        uint16_t * vdst = V_all + blk * v_blk_u16 + (kb * n_dv + dt) * 512;
                        for (int p = 0; p < 16; ++p) {
                            __m256i v0 = load_v16(kb * 32 + 2 * p, dt), v1 = load_v16(kb * 32 + 2 * p + 1, dt);
                            __m256i lo = _mm256_unpacklo_epi16(v0, v1), hi = _mm256_unpackhi_epi16(v0, v1);
                            _mm256_storeu_si256((__m256i *)(vdst + p * 32 +  0), _mm256_permute2x128_si256(lo, hi, 0x20));
                            _mm256_storeu_si256((__m256i *)(vdst + p * 32 + 16), _mm256_permute2x128_si256(lo, hi, 0x31));
                        }
                    }
                }
            }
        }

        float S[QT] = {}, M[QT];
        std::fill_n(M, QT, -INFINITY);
        std::memset(VKQ32, 0, size_t(QT * DV) * sizeof(float));
        for (int qb = 0; qb < 4; ++qb) {
            for (int kt = 0; kt < n_dk; ++kt) {
                uint16_t * qdst = Q_tiles + (qb * n_dk + kt) * 512;
                for (int r = 0; r < 16; ++r) {
                    if (qb * 16 + r < tile_rows) {
                        ggml_amx_cvt_f32_32(ggml_fa_f32_row(q, iq1 + qb * 16 + r, iq2, iq3) + kt * 32, qdst + r * 32);
                    } else {
                        std::memset(qdst + r * 32, 0, 64);
                    }
                }
            }
        }

        const int64_t ic_lo = sw > 0 ? (std::max<int64_t>(0, (int64_t)iq1 - sw) / KVT) * KVT : 0;
        const int64_t ic_hi = sw > 0 ? std::min<int64_t>(nek1, (int64_t)(iq1 + tile_rows - 1) + sw + 1) : nek1;
        const char * mask_base = mask ? ((const char *)mask->data + (iq2 % mask->ne[2]) * mask->nb[2] + (iq3 % mask->ne[3]) * mask->nb[3]) : nullptr;

        for (int64_t ic = ic_lo; ic < ic_hi; ic += KVT) {
            const int64_t blk = ic / KVT;
            const int kv_tile = (int)std::min<int64_t>(KVT, nek1 - ic);
            const uint16_t * K_blk = K_all + blk * k_blk_u16, * V_blk = V_all + blk * v_blk_u16;

            for (int qb = 0; qb < 4; qb += 2) {
                for (int kb = 0; kb < 4; kb += 2) {
                    ggml_amx_gemm_32x32(KQ + qb * 16 * KVT + kb * 16, KVT,
                        Q_tiles + qb * n_dk * 512, Q_tiles + (qb + 1) * n_dk * 512, 512,
                        K_blk   + kb * n_dk * 512, K_blk   + (kb + 1) * n_dk * 512, 512, n_dk, false);
                }
            }

            __mmask16 km[4];
            for (int j = 0; j < 4; ++j) {
                const int rem = kv_tile - j * 16;
                km[j] = rem >= 16 ? 0xFFFFu : (rem > 0 ? ((1u << rem) - 1u) : 0u);
            }
            bool any_active = false;
            std::memset(P_tiles, 0, p_u16 * sizeof(uint16_t));
            for (int tq = 0; tq < tile_rows; ++tq) {
                __m512 r[4], e[4];
                const ggml_fp16_t * mp = mask_base ? ((const ggml_fp16_t *)(mask_base + (iq1 + tq) * mask->nb[1]) + ic) : nullptr;
                #pragma GCC unroll 4
                for (int j = 0; j < 4; ++j) {
                    r[j] = _mm512_mul_ps(_mm512_load_ps(KQ + tq * KVT + j * 16), v_scale);
                    if (kv_tile < KVT) {
                        r[j] = _mm512_mask_mov_ps(v_ninf, km[j], r[j]);
                    }
                    if (mp != nullptr) {
                        r[j] = _mm512_add_ps(r[j], _mm512_cvtph_ps(_mm256_maskz_loadu_epi16(km[j], mp + j * 16)));
                    }
                }
                uint16_t * p0 = P_tiles + ((tq >> 4) * 2 + 0) * 512 + (tq & 15) * 32;
                uint16_t * p1 = P_tiles + ((tq >> 4) * 2 + 1) * 512 + (tq & 15) * 32;
                const float tile_max = _mm512_reduce_max_ps(_mm512_max_ps(_mm512_max_ps(r[0], r[1]), _mm512_max_ps(r[2], r[3])));
                if (tile_max == -INFINITY) {
                    continue;
                }
                any_active = true;
                const float Mnew = fmaxf(M[tq], tile_max);
                if (Mnew > M[tq]) {
                    const float ms = expf(M[tq] - Mnew);
                    ggml_vec_scale_f32(DV, VKQ32 + tq * DV, ms);
                    S[tq] *= ms;
                    M[tq] = Mnew;
                }
                const __m512 vm = _mm512_set1_ps(Mnew);
                #pragma GCC unroll 4
                for (int j = 0; j < 4; ++j) {
                    e[j] = ggml_v_expf(_mm512_sub_ps(r[j], vm));
                }
                S[tq] += _mm512_reduce_add_ps(_mm512_add_ps(_mm512_add_ps(e[0], e[1]), _mm512_add_ps(e[2], e[3])));
                ggml_amx_store_2x16(p0, e[0], e[1]);
                ggml_amx_store_2x16(p1, e[2], e[3]);
            }
            if (!any_active) {
                continue;
            }
            for (int qb = 0; qb < 4; qb += 2) {
                for (int dt = 0; dt < n_dv; dt += 2) {
                    ggml_amx_gemm_32x32(VKQ32 + qb * 16 * DV + dt * 16, DV,
                        P_tiles + qb * 2 * 512, P_tiles + (qb + 1) * 2 * 512, 512,
                        V_blk + dt * 512,       V_blk + (dt + 1) * 512,       n_dv * 512, 2, true);
                }
            }
        }

        for (int tq = 0; tq < tile_rows; ++tq) {
            ggml_vec_scale_f32(DV, VKQ32 + tq * DV, S[tq] == 0.0f ? 0.0f : 1.0f / S[tq]);
            std::memcpy((char *)dst->data + iq3 * dst->nb[3] + (iq1 + tq) * dst->nb[2] + iq2 * dst->nb[1], VKQ32 + tq * DV, size_t(DV) * sizeof(float));
        }
        ir += tile_rows;
    }
    return true;
}
#endif // GGML_AMX_MODE == 2

#endif // GGML_AMX_MODE == 0
