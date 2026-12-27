// Static runtime CPUID + XGETBV dispatcher for x86-64 AVX-512F / AMX-BF16 / AMX-FP16 kernels.
// Compiled without AVX-512/AMX flags and with -fno-lto so portable binaries (e.g. AVX2/SSE4.1) never SIGILL.

#include "amx-fp16.h"

#if defined(GGML_HAS_DISPATCH_AVX512F) || defined(GGML_HAS_DISPATCH_AMX_BF16) || defined(GGML_HAS_DISPATCH_AMX_FP16)

#if defined(__linux__)
#include <sys/syscall.h>
#include <unistd.h>
#endif

namespace {

struct amx_dispatch_ops {
    decltype(&ggml_amx_sgemm_f16_f32)         sgemm = nullptr;
    decltype(&ggml_amx_flash_attn_ext_tiled)  fa    = nullptr;
};

static inline void cpuidex_x86(uint32_t out[4], uint32_t leaf, uint32_t subleaf) {
    __asm__ __volatile__(
        "cpuid"
        : "=a"(out[0]), "=b"(out[1]), "=c"(out[2]), "=d"(out[3])
        : "a"(leaf), "c"(subleaf));
}

static inline uint64_t xgetbv_x86(uint32_t xcr) {
    uint32_t eax, edx;
    __asm__ __volatile__("xgetbv" : "=a"(eax), "=d"(edx) : "c"(xcr));
    return ((uint64_t)edx << 32) | eax;
}

[[maybe_unused]] static bool amx_os_enable() {
#if defined(__linux__)
    return syscall(SYS_arch_prctl, 0x1023, 18) == 0;
#elif defined(_WIN32)
    return true;
#else
    return false;
#endif
}

static amx_dispatch_ops detect_amx_dispatch() {
    uint32_t r[4] = {};
    cpuidex_x86(r, 0, 0);
    if (r[0] < 7) {
        return {};
    }
    cpuidex_x86(r, 1, 0);
    // FMA (12) | OSXSAVE (27) | AVX (28) | F16C (29)
    constexpr uint32_t ecx1_req = (1u << 12) | (1u << 27) | (1u << 28) | (1u << 29);
    if ((r[2] & ecx1_req) != ecx1_req) {
        return {};
    }
    const uint64_t xcr0 = xgetbv_x86(0);
    // SSE (1) | AVX (2) | opmask (5) | ZMM_Hi256 (6) | Hi16_ZMM (7) = 0xE6
    if ((xcr0 & 0xE6ull) != 0xE6ull) {
        return {};
    }
    uint32_t r7[4] = {}, r71[4] = {};
    cpuidex_x86(r7, 7, 0);
    if (r7[0] >= 1) {
        cpuidex_x86(r71, 7, 1);
    }
    // AVX2 (5) | AVX512F (16) | AVX512DQ (17) | AVX512BW (30) | AVX512VL (31)
    constexpr uint32_t ebx7_req = (1u << 5) | (1u << 16) | (1u << 17) | (1u << 30) | (1u << 31);
    if ((r7[1] & ebx7_req) != ebx7_req) {
        return {};
    }
    const bool avx512_bf16 = (r71[0] & (1u << 5)) != 0;
    // XTILECFG (17) | XTILEDATA (18) = 0x60000
    const bool amx_tile    = ((xcr0 & 0x60000ull) == 0x60000ull) && ((r7[3] & (1u << 24)) != 0);

#ifdef GGML_HAS_DISPATCH_AVX512F
    const auto avx512f_fa = ggml_avx512f_flash_attn_ext_tiled;
#else
    const decltype(&ggml_amx_flash_attn_ext_tiled) avx512f_fa = nullptr;
#endif
#ifdef GGML_HAS_DISPATCH_AMX_FP16
    if (amx_tile && ((r71[0] & (1u << 21)) != 0) && amx_os_enable()) {
        return { ggml_amx_fp16_sgemm_f16_f32, ggml_amx_fp16_flash_attn_ext_tiled };
    }
#endif
#ifdef GGML_HAS_DISPATCH_AMX_BF16
    if (amx_tile && avx512_bf16 && ((r7[3] & (1u << 22)) != 0) && amx_os_enable()) {
        return { ggml_amx_bf16_sgemm_f16_f32, avx512f_fa };
    }
#endif
#ifdef GGML_HAS_DISPATCH_AVX512F
    return { ggml_avx512f_sgemm_f16_f32, avx512f_fa };
#endif
    GGML_UNUSED_VARS(avx512_bf16, amx_tile, avx512f_fa);
    return {};
}

static inline const amx_dispatch_ops & get_amx_dispatch() {
    static const amx_dispatch_ops ops = detect_amx_dispatch();
    return ops;
}

} // namespace

bool ggml_amx_sgemm_f16_f32(
        const struct ggml_compute_params * params,
        int64_t m, int64_t n, int64_t k,
        const ggml_fp16_t * A, int64_t lda,
        const float * B, int64_t ldb,
        float * C, int64_t ldc) {
    const auto fn = get_amx_dispatch().sgemm;
    return fn != nullptr && fn(params, m, n, k, A, lda, B, ldb, C, ldc);
}

bool ggml_amx_flash_attn_ext_tiled(struct ggml_tensor * dst, int ir0, int ir1) {
    const auto fn = get_amx_dispatch().fa;
    return fn != nullptr && fn(dst, ir0, ir1);
}

#endif
