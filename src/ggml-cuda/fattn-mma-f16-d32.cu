// With GGML_CUDA_FA_D32_D64_ONLY, the MHA (ncols2=1) MMA FlashAttention instances for head sizes 32 and 64;
// the template-instances/fattn-mma-f16-* files are then not compiled.

#include "fattn-mma-f16.cuh"

#ifdef GGML_CUDA_FA_D32_D64_ONLY
DECL_FATTN_MMA_F16_CASE(32, 32, 32, 1);
DECL_FATTN_MMA_F16_CASE(32, 32, 64, 1);
DECL_FATTN_MMA_F16_CASE(64, 64, 32, 1);
DECL_FATTN_MMA_F16_CASE(64, 64, 64, 1);
#endif // GGML_CUDA_FA_D32_D64_ONLY
