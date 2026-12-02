#!/bin/sh -e
# Replace lib/ggml with the ggml of a llama.cpp commit; run from the repository root
COMMIT="${1:?usage: $0 <llama.cpp commit>}"
TMP="$(mktemp -d)"
git clone --filter=blob:none --no-checkout https://github.com/ggml-org/llama.cpp.git "${TMP}/llama.cpp"
git -C "${TMP}/llama.cpp" checkout "${COMMIT}" -- ggml LICENSE
rm -rf lib/ggml
cp -R "${TMP}/llama.cpp/ggml" lib/ggml
cp "${TMP}/llama.cpp/LICENSE" lib/ggml/LICENSE
git -C "${TMP}/llama.cpp" rev-parse --short=7 "${COMMIT}" > lib/ggml/VENDORED_FROM_LLAMACPP.txt
rm -rf "${TMP}"
# ModernProst's changes to the ggml CUDA kernels
if ! git apply --directory=lib/ggml util/ggml-modernprost.patch; then
    echo "util/ggml-modernprost.patch does not apply to this ggml, update it" >&2
    exit 1
fi
