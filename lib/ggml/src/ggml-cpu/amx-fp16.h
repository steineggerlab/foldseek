#pragma once

#include "ggml-cpu-impl.h"
#include "ggml-impl.h"

#include <algorithm>
#include <cstdint>

static inline void ggml_split_2d_strips(
        int64_t m, int64_t n, int64_t mr, int64_t nr, int ith, int nth,
        int64_t & m0, int64_t & m1, int64_t & n0, int64_t & n1) {
    m0 = 0; m1 = m; n0 = 0; n1 = n;
    if (nth <= 1) {
        return;
    }
    const int64_t m_strips = (m + mr - 1) / mr;
    const int64_t n_strips = (n + nr - 1) / nr;
    int tm = 1;
    int64_t best_work = m_strips * n_strips + 1;
    for (int d = 1; d <= nth; ++d) {
        if (nth % d != 0) {
            continue;
        }
        const int tn_c = nth / d;
        const int64_t work = ((m_strips + d - 1) / d) * ((n_strips + tn_c - 1) / tn_c);
        if (work < best_work || (work == best_work && d > tm)) {
            best_work = work;
            tm = d;
        }
    }
    const int tn = nth / tm;
    const int im = ith % tm;
    const int in = ith / tm;
    m0 = std::min(m, ((m_strips * im) / tm) * mr);
    m1 = std::min(m, ((m_strips * (im + 1)) / tm) * mr);
    n0 = std::min(n, ((n_strips * in) / tn) * nr);
    n1 = std::min(n, ((n_strips * (in + 1)) / tn) * nr);
}

static inline const float * ggml_fa_f32_row(const struct ggml_tensor * t, int64_t i1, int64_t i2, int64_t i3) {
    return (const float *)((const char *)t->data + i1 * t->nb[1] + i2 * t->nb[2] + i3 * t->nb[3]);
}

template <typename T>
struct ggml_aligned_buf {
    T * data = nullptr;
    size_t cap = 0;
    T * ensure(size_t n) {
        if (n > cap) {
            if (data != nullptr) {
                ggml_aligned_free(data, cap * sizeof(T));
            }
            const size_t new_cap = std::max(n, cap * 2);
            data = static_cast<T *>(ggml_aligned_malloc(new_cap * sizeof(T)));
            cap = data != nullptr ? new_cap : 0;
        }
        return data;
    }
    ~ggml_aligned_buf() {
        if (data != nullptr) {
            ggml_aligned_free(data, cap * sizeof(T));
        }
    }
};

struct ggml_fa_kv_cache {
    int i3 = -1, i2 = -1;
    int64_t lo = 0, hi = 0;
    bool miss(int a3, int a2, int64_t a_lo, int64_t a_hi) {
        if (a3 == i3 && a2 == i2 && a_lo >= lo && a_hi <= hi) {
            return false;
        }
        i3 = a3; i2 = a2; lo = a_lo; hi = a_hi;
        return true;
    }
};

#if defined(__AVX2__)
static inline void ggml_transpose_8x8_f32(const __m256 r[8], float * dst, int64_t dst_stride) {
    __m256 t0 = _mm256_unpacklo_ps(r[0], r[1]), t1 = _mm256_unpackhi_ps(r[0], r[1]);
    __m256 t2 = _mm256_unpacklo_ps(r[2], r[3]), t3 = _mm256_unpackhi_ps(r[2], r[3]);
    __m256 t4 = _mm256_unpacklo_ps(r[4], r[5]), t5 = _mm256_unpackhi_ps(r[4], r[5]);
    __m256 t6 = _mm256_unpacklo_ps(r[6], r[7]), t7 = _mm256_unpackhi_ps(r[6], r[7]);
    __m256 s0 = _mm256_shuffle_ps(t0, t2, 0x44), s1 = _mm256_shuffle_ps(t0, t2, 0xee);
    __m256 s2 = _mm256_shuffle_ps(t1, t3, 0x44), s3 = _mm256_shuffle_ps(t1, t3, 0xee);
    __m256 s4 = _mm256_shuffle_ps(t4, t6, 0x44), s5 = _mm256_shuffle_ps(t4, t6, 0xee);
    __m256 s6 = _mm256_shuffle_ps(t5, t7, 0x44), s7 = _mm256_shuffle_ps(t5, t7, 0xee);
    _mm256_storeu_ps(dst + 0 * dst_stride, _mm256_permute2f128_ps(s0, s4, 0x20));
    _mm256_storeu_ps(dst + 1 * dst_stride, _mm256_permute2f128_ps(s1, s5, 0x20));
    _mm256_storeu_ps(dst + 2 * dst_stride, _mm256_permute2f128_ps(s2, s6, 0x20));
    _mm256_storeu_ps(dst + 3 * dst_stride, _mm256_permute2f128_ps(s3, s7, 0x20));
    _mm256_storeu_ps(dst + 4 * dst_stride, _mm256_permute2f128_ps(s0, s4, 0x31));
    _mm256_storeu_ps(dst + 5 * dst_stride, _mm256_permute2f128_ps(s1, s5, 0x31));
    _mm256_storeu_ps(dst + 6 * dst_stride, _mm256_permute2f128_ps(s2, s6, 0x31));
    _mm256_storeu_ps(dst + 7 * dst_stride, _mm256_permute2f128_ps(s3, s7, 0x31));
}
#endif

#if defined(GGML_HAS_DISPATCH_AVX512F) || defined(GGML_HAS_DISPATCH_AMX_BF16) || defined(GGML_HAS_DISPATCH_AMX_FP16) || defined(GGML_AMX_MODE)
bool ggml_avx512f_sgemm_f16_f32(const struct ggml_compute_params *, int64_t, int64_t, int64_t, const ggml_fp16_t *, int64_t, const float *, int64_t, float *, int64_t);
bool ggml_avx512f_flash_attn_ext_tiled(struct ggml_tensor *, int, int);
bool ggml_amx_bf16_sgemm_f16_f32(const struct ggml_compute_params *, int64_t, int64_t, int64_t, const ggml_fp16_t *, int64_t, const float *, int64_t, float *, int64_t);
bool ggml_amx_fp16_sgemm_f16_f32(const struct ggml_compute_params *, int64_t, int64_t, int64_t, const ggml_fp16_t *, int64_t, const float *, int64_t, float *, int64_t);
bool ggml_amx_fp16_flash_attn_ext_tiled(struct ggml_tensor *, int, int);

bool ggml_amx_sgemm_f16_f32(
        const struct ggml_compute_params * params,
        int64_t m, int64_t n, int64_t k,
        const ggml_fp16_t * A, int64_t lda,
        const float * B, int64_t ldb,
        float * C, int64_t ldc);

bool ggml_amx_flash_attn_ext_tiled(struct ggml_tensor * dst, int ir0, int ir1);
#else
static inline bool ggml_amx_sgemm_f16_f32(
        const struct ggml_compute_params *, int64_t, int64_t, int64_t,
        const ggml_fp16_t *, int64_t, const float *, int64_t, float *, int64_t) {
    return false;
}

static inline bool ggml_amx_flash_attn_ext_tiled(struct ggml_tensor *, int, int) {
    return false;
}
#endif
