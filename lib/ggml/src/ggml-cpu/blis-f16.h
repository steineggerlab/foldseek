#pragma once

// Packed F16 x F32 -> F32 GEMM shared by llamafile/sgemm.cpp (baseline AVX2/NEON/native AVX-512F)
// and amx-fp16-kernels.cpp (runtime-dispatched AVX-512F from portable AVX2 builds).
// Macro-kernel follows the BLIS 5-loop packed-panel algorithm (Van Zee & van de Geijn, ACM TOMS 2015).
// Pack-on-the-fly F16 -> F32 widening + native F32 outer-product microkernel sizing (AVX-512F 64x6,
// AVX2+FMA 16x6, AArch64 NEON 16x6 with indexed-lane FMLA) adapted from sarah-quinones/gemm
// (https://github.com/sarah-quinones/gemm, MIT License; gemm-f16 / gemm-f32), reimplemented in C++
// for ggml row-major A[m,k] x B[n,k] -> C[n,m] without F32 -> F16 activation roundtrips.

#include "amx-fp16.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(__AVX512F__) || (defined(__AVX2__) && defined(__FMA__) && defined(__F16C__)) \
    || (defined(__aarch64__) && defined(__ARM_NEON) && !defined(_MSC_VER))

namespace ggml_blis_f16 {

static inline float to_f32(float x) { return x; }

#if defined(__AVX512F__) || (defined(__AVX2__) && defined(__FMA__) && defined(__F16C__))
static inline float to_f32(ggml_fp16_t h) { return _mm_cvtss_f32(_mm_cvtph_ps(_mm_cvtsi32_si128(h))); }
static constexpr int PACK_BLK = 8;
using pack_vec_t = __m256;
static inline pack_vec_t load_pack_row(const ggml_fp16_t * p) { return _mm256_cvtph_ps(_mm_loadu_si128((const __m128i *) p)); }
static inline pack_vec_t load_pack_row(const float * p)       { return _mm256_loadu_ps(p); }
static inline void transpose_pack_blk(const pack_vec_t r[8], float * dst, int64_t s) { ggml_transpose_8x8_f32(r, dst, s); }
#else
static inline float to_f32(ggml_fp16_t h) { return GGML_CPU_FP16_TO_FP32(h); }
static constexpr int PACK_BLK = 4;
using pack_vec_t = float32x4_t;
static inline pack_vec_t load_pack_row(const ggml_fp16_t * p) { return vcvt_f32_f16(vld1_f16((const float16_t *) p)); }
static inline pack_vec_t load_pack_row(const float * p)       { return vld1q_f32(p); }
static inline void transpose_pack_blk(const pack_vec_t r[4], float * dst, int64_t s) {
    float32x4_t t0 = vtrn1q_f32(r[0], r[1]), t1 = vtrn2q_f32(r[0], r[1]);
    float32x4_t t2 = vtrn1q_f32(r[2], r[3]), t3 = vtrn2q_f32(r[2], r[3]);
    vst1q_f32(dst + 0 * s, vreinterpretq_f32_f64(vtrn1q_f64(vreinterpretq_f64_f32(t0), vreinterpretq_f64_f32(t2))));
    vst1q_f32(dst + 1 * s, vreinterpretq_f32_f64(vtrn1q_f64(vreinterpretq_f64_f32(t1), vreinterpretq_f64_f32(t3))));
    vst1q_f32(dst + 2 * s, vreinterpretq_f32_f64(vtrn2q_f64(vreinterpretq_f64_f32(t0), vreinterpretq_f64_f32(t2))));
    vst1q_f32(dst + 3 * s, vreinterpretq_f32_f64(vtrn2q_f64(vreinterpretq_f64_f32(t1), vreinterpretq_f64_f32(t3))));
}
#endif

#if defined(__AVX512F__)
using vec_t = __m512;
static constexpr int LANES = 16, RM_MAX = 4, MC = 256;
static inline vec_t v_zero()                           { return _mm512_setzero_ps(); }
static inline vec_t v_loadu(const float * p)           { return _mm512_loadu_ps(p); }
static inline void  v_storeu(float * p, vec_t v)       { _mm512_storeu_ps(p, v); }
static inline vec_t v_set1(float s)                    { return _mm512_set1_ps(s); }
static inline vec_t v_add(vec_t a, vec_t b)            { return _mm512_add_ps(a, b); }
static inline vec_t v_sub(vec_t a, vec_t b)            { return _mm512_sub_ps(a, b); }
static inline vec_t v_mul(vec_t a, vec_t b)            { return _mm512_mul_ps(a, b); }
static inline vec_t v_max(vec_t a, vec_t b)            { return _mm512_max_ps(a, b); }
static inline vec_t v_fmadd(vec_t a, vec_t b, vec_t c) { return _mm512_fmadd_ps(a, b, c); }
static inline vec_t v_load_f16(const ggml_fp16_t * p)  { return _mm512_cvtph_ps(_mm256_loadu_si256((const __m256i *) p)); }
static inline float v_hmax(vec_t v)                    { return _mm512_reduce_max_ps(v); }
static inline float v_hsum(vec_t v)                    { return _mm512_reduce_add_ps(v); }
#elif defined(__AVX2__) && defined(__FMA__) && defined(__F16C__)
using vec_t = __m256;
static constexpr int LANES = 8, RM_MAX = 2, MC = 192;
static inline vec_t v_zero()                           { return _mm256_setzero_ps(); }
static inline vec_t v_loadu(const float * p)           { return _mm256_loadu_ps(p); }
static inline void  v_storeu(float * p, vec_t v)       { _mm256_storeu_ps(p, v); }
static inline vec_t v_set1(float s)                    { return _mm256_set1_ps(s); }
static inline vec_t v_add(vec_t a, vec_t b)            { return _mm256_add_ps(a, b); }
static inline vec_t v_sub(vec_t a, vec_t b)            { return _mm256_sub_ps(a, b); }
static inline vec_t v_mul(vec_t a, vec_t b)            { return _mm256_mul_ps(a, b); }
static inline vec_t v_max(vec_t a, vec_t b)            { return _mm256_max_ps(a, b); }
static inline vec_t v_fmadd(vec_t a, vec_t b, vec_t c) { return _mm256_fmadd_ps(a, b, c); }
static inline vec_t v_load_f16(const ggml_fp16_t * p)  { return _mm256_cvtph_ps(_mm_loadu_si128((const __m128i *) p)); }
static inline float v_hmax(vec_t v) {
    __m128 x = _mm_max_ps(_mm256_castps256_ps128(v), _mm256_extractf128_ps(v, 1));
    x = _mm_max_ps(x, _mm_movehl_ps(x, x));
    return _mm_cvtss_f32(_mm_max_ps(x, _mm_shuffle_ps(x, x, 1)));
}
static inline float v_hsum(vec_t v) {
    __m128 x = _mm_add_ps(_mm256_castps256_ps128(v), _mm256_extractf128_ps(v, 1));
    x = _mm_add_ps(x, _mm_movehl_ps(x, x));
    return _mm_cvtss_f32(_mm_add_ps(x, _mm_shuffle_ps(x, x, 1)));
}
#else // AArch64 NEON
using vec_t = float32x4_t;
static constexpr int LANES = 4, RM_MAX = 4, MC = 192;
static inline vec_t v_zero()                           { return vdupq_n_f32(0.0f); }
static inline vec_t v_loadu(const float * p)           { return vld1q_f32(p); }
static inline void  v_storeu(float * p, vec_t v)       { vst1q_f32(p, v); }
static inline vec_t v_set1(float s)                    { return vdupq_n_f32(s); }
static inline vec_t v_add(vec_t a, vec_t b)            { return vaddq_f32(a, b); }
static inline vec_t v_sub(vec_t a, vec_t b)            { return vsubq_f32(a, b); }
static inline vec_t v_mul(vec_t a, vec_t b)            { return vmulq_f32(a, b); }
static inline vec_t v_max(vec_t a, vec_t b)            { return vmaxq_f32(a, b); }
static inline vec_t v_load_f16(const ggml_fp16_t * p)  { return vcvt_f32_f16(vld1_f16((const float16_t *) p)); }
static inline float v_hmax(vec_t v)                    { return vmaxvq_f32(v); }
static inline float v_hsum(vec_t v)                    { return vaddvq_f32(v); }
#endif

static constexpr int MR = RM_MAX * LANES;
static constexpr int NR = 6, KC = 256, NC = 264;

template <int RM>
static inline void fma_step(const float * a, const float * b, vec_t c[RM][NR]) {
#if defined(__aarch64__) && defined(__ARM_NEON)
    const float32x4_t b0 = vld1q_f32(b);
    const float32x2_t b1 = vld1_f32(b + 4);
    for (int r = 0; r < RM; ++r) {
        const float32x4_t av = vld1q_f32(a + r * LANES);
        c[r][0] = vfmaq_laneq_f32(c[r][0], av, b0, 0);
        c[r][1] = vfmaq_laneq_f32(c[r][1], av, b0, 1);
        c[r][2] = vfmaq_laneq_f32(c[r][2], av, b0, 2);
        c[r][3] = vfmaq_laneq_f32(c[r][3], av, b0, 3);
        c[r][4] = vfmaq_lane_f32 (c[r][4], av, b1, 0);
        c[r][5] = vfmaq_lane_f32 (c[r][5], av, b1, 1);
    }
#else
    vec_t av[RM];
    for (int r = 0; r < RM; ++r) {
        av[r] = v_loadu(a + r * LANES);
    }
    for (int j = 0; j < NR; ++j) {
        const vec_t bv = v_set1(b[j]);
        for (int r = 0; r < RM; ++r) {
            c[r][j] = v_fmadd(av[r], bv, c[r][j]);
        }
    }
#endif
}

template <typename T>
static inline void pack_a(
        int64_t mc, int64_t kc, const char * A_bytes, size_t lda_bytes, float * packA) {
    for (int64_t ir = 0; ir < mc; ir += MR) {
        const int64_t mr = std::min<int64_t>(MR, mc - ir);
        const int64_t mr_pad = ((mr + LANES - 1) / LANES) * LANES;
        float * dst = packA + ir * kc;
        int64_t i = 0;
        for (; i + PACK_BLK <= mr; i += PACK_BLK) {
            const char * base = A_bytes + size_t(ir + i) * lda_bytes;
            int64_t p = 0;
            for (; p + PACK_BLK <= kc; p += PACK_BLK) {
                pack_vec_t r[PACK_BLK];
                for (int j = 0; j < PACK_BLK; ++j) {
                    r[j] = load_pack_row((const T *)(base + size_t(j) * lda_bytes) + p);
                }
                transpose_pack_blk(r, dst + p * MR + i, MR);
            }
            for (; p < kc; ++p) {
                for (int64_t j = 0; j < PACK_BLK; ++j) {
                    dst[p * MR + i + j] = to_f32(((const T *)(base + size_t(j) * lda_bytes))[p]);
                }
            }
        }
        for (; i < mr; ++i) {
            const T * row = (const T *)(A_bytes + size_t(ir + i) * lda_bytes);
            for (int64_t p = 0; p < kc; ++p) {
                dst[p * MR + i] = to_f32(row[p]);
            }
        }
        if (mr < mr_pad) {
            for (int64_t p = 0; p < kc; ++p) {
                std::memset(dst + p * MR + mr, 0, size_t(mr_pad - mr) * sizeof(float));
            }
        }
    }
}

static inline void pack_b_f32(
        int64_t nc, int64_t kc, const char * B_bytes, size_t ldb_bytes, float * packB) {
    for (int64_t jr = 0; jr < nc; jr += NR) {
        const int64_t nr = std::min<int64_t>(NR, nc - jr);
        float * dst = packB + jr * kc;
        if (nr == NR) {
            const float * b0 = (const float *)(B_bytes + size_t(jr + 0) * ldb_bytes);
            const float * b1 = (const float *)(B_bytes + size_t(jr + 1) * ldb_bytes);
            const float * b2 = (const float *)(B_bytes + size_t(jr + 2) * ldb_bytes);
            const float * b3 = (const float *)(B_bytes + size_t(jr + 3) * ldb_bytes);
            const float * b4 = (const float *)(B_bytes + size_t(jr + 4) * ldb_bytes);
            const float * b5 = (const float *)(B_bytes + size_t(jr + 5) * ldb_bytes);
            for (int64_t p = 0; p < kc; ++p) {
                float * d = dst + p * NR;
                d[0] = b0[p]; d[1] = b1[p]; d[2] = b2[p]; d[3] = b3[p]; d[4] = b4[p]; d[5] = b5[p];
            }
        } else {
            for (int64_t p = 0; p < kc; ++p) {
                for (int64_t j = 0; j < nr; ++j) {
                    dst[p * NR + j] = ((const float *)(B_bytes + size_t(jr + j) * ldb_bytes))[p];
                }
                for (int64_t j = nr; j < NR; ++j) {
                    dst[p * NR + j] = 0.0f;
                }
            }
        }
    }
}

#if defined(_MSC_VER)
#define GGML_BLIS_NOINLINE __declspec(noinline)
#else
#define GGML_BLIS_NOINLINE __attribute__((__noinline__))
#endif

template <int RM>
static inline GGML_BLIS_NOINLINE void ukernel_f32(
        int64_t kc, const float * GGML_RESTRICT ap, const float * GGML_RESTRICT bp,
        float * GGML_RESTRICT C, int64_t ldc, bool first_k) {
    vec_t c[RM][NR];
    for (int j = 0; j < NR; ++j) {
        for (int r = 0; r < RM; ++r) {
            c[r][j] = first_k ? v_zero() : v_loadu(C + j * ldc + r * LANES);
        }
    }
    int64_t p = 0;
    for (; p + 2 <= kc; p += 2) {
        fma_step<RM>(ap,      bp,      c);
        fma_step<RM>(ap + MR, bp + NR, c);
        ap += 2 * MR;
        bp += 2 * NR;
    }
    if (p < kc) {
        fma_step<RM>(ap, bp, c);
    }
    for (int j = 0; j < NR; ++j) {
        for (int r = 0; r < RM; ++r) {
            v_storeu(C + j * ldc + r * LANES, c[r][j]);
        }
    }
}

template <int RM>
static inline void run_ukernel(
        int64_t kc, const float * ap, const float * bp,
        float * C, int64_t ldc, int64_t mr, int64_t nr, bool first_k) {
    static constexpr int M_TILE = RM * LANES;
    if (mr == M_TILE && nr == NR) {
        ukernel_f32<RM>(kc, ap, bp, C, ldc, first_k);
        return;
    }
    alignas(64) float tmp[NR][M_TILE] = {};
    if (!first_k) {
        for (int64_t j = 0; j < nr; ++j) {
            std::memcpy(tmp[j], C + j * ldc, size_t(mr) * sizeof(float));
        }
    }
    ukernel_f32<RM>(kc, ap, bp, tmp[0], M_TILE, first_k);
    for (int64_t j = 0; j < nr; ++j) {
        std::memcpy(C + j * ldc, tmp[j], size_t(mr) * sizeof(float));
    }
}

static inline void dispatch_ukernel(
        int64_t kc, const float * ap, const float * bp,
        float * C, int64_t ldc, int64_t mr, int64_t nr, bool first_k) {
    const int rm = (int) ((mr + LANES - 1) / LANES);
    if (rm >= RM_MAX) {
        run_ukernel<RM_MAX>(kc, ap, bp, C, ldc, mr, nr, first_k);
    } else if constexpr (RM_MAX == 4) {
        if (rm == 3)      run_ukernel<3>(kc, ap, bp, C, ldc, mr, nr, first_k);
        else if (rm == 2) run_ukernel<2>(kc, ap, bp, C, ldc, mr, nr, first_k);
        else              run_ukernel<1>(kc, ap, bp, C, ldc, mr, nr, first_k);
    } else {
        run_ukernel<1>(kc, ap, bp, C, ldc, mr, nr, first_k);
    }
}

static inline void run_packed_gemm(
        int64_t m, int64_t n, int64_t k,
        const float * packA, int64_t a_strip_k, const float * packB,
        float * C, int64_t ldc, bool first_k) {
    for (int64_t jr = 0; jr < n; jr += NR) {
        const int64_t nr = std::min<int64_t>(NR, n - jr);
        const float * bp = packB + jr * k;
        for (int64_t ir = 0; ir < m; ir += MR) {
            const int64_t mr = std::min<int64_t>(MR, m - ir);
            dispatch_ukernel(k, packA + ir * a_strip_k, bp, C + jr * ldc + ir, ldc, mr, nr, first_k);
        }
    }
}

} // namespace ggml_blis_f16

static inline bool ggml_blis_sgemm_f16_f32(
        const struct ggml_compute_params * params,
        int64_t m, int64_t n, int64_t k,
        const ggml_fp16_t * A, int64_t lda,
        const float * B, int64_t ldb,
        float * C, int64_t ldc) {
    using namespace ggml_blis_f16;
    if (n < 4 || m <= 0 || k <= 0) {
        return false;
    }
    int64_t m0, m1, n0, n1;
    ggml_split_2d_strips(m, n, MR, NR, params->ith, params->nth, m0, m1, n0, n1);
    if (m0 >= m1 || n0 >= n1) {
        return true;
    }

    thread_local ggml_aligned_buf<float> slab;
    float * packA = slab.ensure(size_t(MC + NC) * KC);
    float * packB = packA + size_t(MC) * KC;

    for (int64_t jc = n0; jc < n1; jc += NC) {
        const int64_t nc = std::min<int64_t>(NC, n1 - jc);
        for (int64_t pc = 0; pc < k; pc += KC) {
            const int64_t kc = std::min<int64_t>(KC, k - pc);
            const bool first_k = (pc == 0);
            pack_b_f32(nc, kc, (const char *)(B + jc * ldb + pc), size_t(ldb) * sizeof(float), packB);
            for (int64_t ic = m0; ic < m1; ic += MC) {
                const int64_t mc = std::min<int64_t>(MC, m1 - ic);
                pack_a<ggml_fp16_t>(mc, kc, (const char *)(A + ic * lda + pc), size_t(lda) * sizeof(ggml_fp16_t), packA);
                run_packed_gemm(mc, nc, kc, packA, kc, packB, C + jc * ldc + ic, ldc, first_k);
            }
        }
    }
    return true;
}

#if defined(GGML_BLIS_ENABLE_FA) && ( \
    (defined(__AVX512F__) && defined(__AVX512DQ__)) || \
    (!defined(__AVX512F__) && defined(__AVX2__) && defined(__FMA__) && defined(__F16C__)) || \
    (defined(__aarch64__) && defined(__ARM_NEON) && !defined(_MSC_VER)))
#define GGML_BLIS_HAS_FA 1
namespace ggml_blis_f16 {
static inline vec_t v_exp(vec_t x) {
#if defined(__ARM_FEATURE_SVE)
    alignas(16) float tmp[4];
    vst1q_f32(tmp, x);
    const svbool_t pg = svwhilelt_b32(0, 4);
    svst1_f32(pg, tmp, ggml_v_expf(pg, svld1_f32(pg, tmp)));
    return vld1q_f32(tmp);
#else
    return ggml_v_expf(x);
#endif
}
} // namespace ggml_blis_f16

// Pure-FP32 tiled FlashAttention reusing the BLIS ukernel_f32 + per-head cached K/V panels.
static inline bool ggml_blis_flash_attn_ext_tiled(struct ggml_tensor * dst, int ir0, int ir1) {
    using namespace ggml_blis_f16;
    const ggml_tensor * q = dst->src[0], * k = dst->src[1], * v = dst->src[2], * mask = dst->src[3];
    const float scale = ggml_get_op_params_f32(dst, 0);
    const float max_bias = ggml_get_op_params_f32(dst, 1);
    const float logit_softcap = ggml_get_op_params_f32(dst, 2);

    const int64_t DK = k->ne[0], DV = v->ne[0];
    if (q->type != GGML_TYPE_F32 || k->type != GGML_TYPE_F32 || v->type != GGML_TYPE_F32 || dst->type != GGML_TYPE_F32 ||
            (mask != nullptr && mask->type != GGML_TYPE_F16) ||
            max_bias != 0.0f || logit_softcap != 0.0f || dst->src[4] != nullptr ||
            DK <= 0 || DV <= 0 || DK > 256 || DV > 256) {
        return false;
    }

    const int64_t neq1 = q->ne[1], neq2 = q->ne[2], nek1 = k->ne[1];
    const int64_t rk2 = neq2 / k->ne[2], rk3 = q->ne[3] / k->ne[3];
    const int64_t rv2 = neq2 / v->ne[2], rv3 = q->ne[3] / v->ne[3];
    const int32_t sw = ggml_get_op_params_i32(dst, 5);

    static constexpr int QT = 48, KVT = 64;
    static constexpr int NV = KVT / LANES;
    const int64_t n_kv_blocks = (nek1 + KVT - 1) / KVT;
    const int64_t k_strips = (KVT + MR - 1) / MR;
    const int64_t v_strips = (DV + MR - 1) / MR;
    const size_t k_blk_f = size_t(k_strips) * MR * DK;
    const size_t v_blk_f = size_t(v_strips) * MR * KVT;
    const size_t kq_f    = size_t(QT) * KVT;
    const size_t packP_f = size_t(QT) * KVT;
    const size_t packQ_f = size_t(QT) * DK;
    const size_t vkq_f   = size_t(QT) * DV;

    thread_local ggml_aligned_buf<float> work;
    float * base  = work.ensure(kq_f + packP_f + packQ_f + vkq_f + size_t(n_kv_blocks) * (k_blk_f + v_blk_f));
    float * KQ    = base;
    float * packP = KQ + kq_f;
    float * packQ = packP + packP_f;
    float * VKQ   = packQ + packQ_f;
    float * K_all = VKQ + vkq_f;
    float * V_all = K_all + size_t(n_kv_blocks) * k_blk_f;

    const vec_t v_scale = v_set1(scale);
    const vec_t v_ninf  = v_set1(-INFINITY);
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
                const int64_t kv_tile = std::min<int64_t>(KVT, nek1 - ic);
                pack_a<float>(kv_tile, DK, (const char *)ggml_fa_f32_row(k, ic, ik2, ik3), k->nb[1], K_all + blk * k_blk_f);
            }
        }
        if (v_cache.miss(iv3, iv2, blk_lo, blk_hi)) {
            for (int64_t blk = blk_lo; blk < blk_hi; ++blk) {
                const int64_t ic = blk * KVT;
                const int64_t kv_tile = std::min<int64_t>(KVT, nek1 - ic);
                const char * v_base = (const char *)ggml_fa_f32_row(v, ic, iv2, iv3);
                float * V_blk = V_all + blk * v_blk_f;
                for (int64_t id = 0; id < DV; id += MR) {
                    const int64_t mr = std::min<int64_t>(MR, DV - id);
                    const int64_t mr_pad = ((mr + LANES - 1) / LANES) * LANES;
                    float * vdst = V_blk + id * KVT;
                    for (int64_t p = 0; p < kv_tile; ++p) {
                        std::memcpy(vdst + p * MR, (const float *)(v_base + size_t(p) * v->nb[1]) + id, size_t(mr) * sizeof(float));
                        if (mr < mr_pad) {
                            std::memset(vdst + p * MR + mr, 0, size_t(mr_pad - mr) * sizeof(float));
                        }
                    }
                }
            }
        }

        pack_b_f32(tile_rows, DK, (const char *)ggml_fa_f32_row(q, iq1, iq2, iq3), q->nb[1], packQ);

        float S[QT] = {}, M[QT];
        std::fill_n(M, QT, -INFINITY);
        std::memset(VKQ, 0, size_t(tile_rows) * DV * sizeof(float));

        const int64_t ic_lo = sw > 0 ? (std::max<int64_t>(0, (int64_t)iq1 - sw) / KVT) * KVT : 0;
        const int64_t ic_hi = sw > 0 ? std::min<int64_t>(nek1, (int64_t)(iq1 + tile_rows - 1) + sw + 1) : nek1;
        const char * mask_base = mask ? ((const char *)mask->data + (iq2 % mask->ne[2]) * mask->nb[2] + (iq3 % mask->ne[3]) * mask->nb[3]) : nullptr;

        for (int64_t ic = ic_lo; ic < ic_hi; ic += KVT) {
            const int64_t blk = ic / KVT;
            const int kv_tile = (int)std::min<int64_t>(KVT, nek1 - ic);
            const float * K_blk = K_all + blk * k_blk_f;
            const float * V_blk = V_all + blk * v_blk_f;

            run_packed_gemm(kv_tile, tile_rows, DK, K_blk, DK, packQ, KQ, KVT, true);

            bool any_active = false;
            alignas(64) float r_buf[KVT];
            for (int tq = 0; tq < tile_rows; ++tq) {
                float * kq_row = KQ + tq * KVT;
                const ggml_fp16_t * mp = mask_base ? ((const ggml_fp16_t *)(mask_base + (iq1 + tq) * mask->nb[1]) + ic) : nullptr;
                vec_t vmax = v_ninf;
                if (kv_tile == KVT) {
                    for (int j = 0; j < NV; ++j) {
                        vec_t rv = v_mul(v_loadu(kq_row + j * LANES), v_scale);
                        if (mp != nullptr) {
                            rv = v_add(rv, v_load_f16(mp + j * LANES));
                        }
                        v_storeu(r_buf + j * LANES, rv);
                        vmax = v_max(vmax, rv);
                    }
                } else {
                    for (int ik = 0; ik < kv_tile; ++ik) {
                        r_buf[ik] = kq_row[ik] * scale + (mp ? to_f32(mp[ik]) : 0.0f);
                    }
                    for (int ik = kv_tile; ik < KVT; ++ik) {
                        r_buf[ik] = -INFINITY;
                    }
                    for (int j = 0; j < NV; ++j) {
                        vmax = v_max(vmax, v_loadu(r_buf + j * LANES));
                    }
                }
                const float tile_max = v_hmax(vmax);
                if (tile_max == -INFINITY) {
                    std::memset(kq_row, 0, size_t(kv_tile) * sizeof(float));
                    continue;
                }
                any_active = true;
                const float Mnew = fmaxf(M[tq], tile_max);
                if (Mnew > M[tq]) {
                    const float ms = expf(M[tq] - Mnew);
                    ggml_vec_scale_f32(DV, VKQ + tq * DV, ms);
                    S[tq] *= ms;
                    M[tq] = Mnew;
                }
                const vec_t vm = v_set1(Mnew);
                vec_t vsum = v_zero();
                for (int j = 0; j < NV; ++j) {
                    const vec_t ev = v_exp(v_sub(v_loadu(r_buf + j * LANES), vm));
                    v_storeu(kq_row + j * LANES, ev);
                    vsum = v_add(vsum, ev);
                }
                S[tq] += v_hsum(vsum);
            }
            if (!any_active) {
                continue;
            }

            pack_b_f32(tile_rows, kv_tile, (const char *)KQ, size_t(KVT) * sizeof(float), packP);
            run_packed_gemm(DV, tile_rows, kv_tile, V_blk, KVT, packP, VKQ, DV, false);
        }

        for (int tq = 0; tq < tile_rows; ++tq) {
            ggml_vec_scale_f32(DV, VKQ + tq * DV, S[tq] == 0.0f ? 0.0f : 1.0f / S[tq]);
            std::memcpy((char *)dst->data + iq3 * dst->nb[3] + (iq1 + tq) * dst->nb[2] + iq2 * dst->nb[1], VKQ + tq * DV, size_t(DV) * sizeof(float));
        }
        ir += tile_rows;
    }
    return true;
}
#endif

#endif // defined(__AVX512F__) || (defined(__AVX2__) && defined(__FMA__) && defined(__F16C__)) || AArch64 NEON

#if defined(GGML_BLIS_ENABLE_FA) && !defined(GGML_BLIS_HAS_FA)
static inline bool ggml_blis_flash_attn_ext_tiled(struct ggml_tensor *, int, int) {
    return false;
}
#endif
