#include "ModernProst.h"

#include "ggml.h"
#include "ggml-alloc.h"
#include "ggml-backend.h"
#include "ggml-cpu.h"
#include "gguf.h"

#include <cmath>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <map>
#include <unordered_set>
#include <vector>
#include <algorithm>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {
[[noreturn]] void fail(const std::string & msg) {
    fflush(stdout);
    fprintf(stderr, "%s\n", msg.c_str());
    exit(EXIT_FAILURE);
}
}

namespace {

ggml_tensor * need(ggml_context * ctx, const std::string & name) {
    ggml_tensor * t = ggml_get_tensor(ctx, name.c_str());
    if (t == nullptr) {
        fail("ModernProst: missing tensor '" + name + "'");
    }
    return t;
}

static ggml_tensor * mp_mul_mat(ggml_context * ctx, ggml_tensor * a, ggml_tensor * b, bool f16_out = false) {
    ggml_tensor * r = ggml_mul_mat(ctx, a, b);
    if (f16_out) {
        r->type  = GGML_TYPE_F16;
        r->nb[0] = ggml_type_size(GGML_TYPE_F16);
        r->nb[1] = r->nb[0] * r->ne[0];
        r->nb[2] = r->nb[1] * r->ne[1];
        r->nb[3] = r->nb[2] * r->ne[2];
    }
    return r;
}

static bool backend_supports_f16_act(ggml_backend_t backend, ggml_tensor * w, int64_t hd, bool & mask_1d_out) {
    mask_1d_out = false;
    ggml_context * pctx = ggml_init({ ggml_tensor_overhead() * 10, nullptr, true });
    ggml_tensor * x   = ggml_new_tensor_2d(pctx, GGML_TYPE_F16, w->ne[0], 16);
    ggml_tensor * mm  = mp_mul_mat(pctx, w, x, true);
    ggml_tensor * add = ggml_add(pctx, mm, ggml_new_tensor_1d(pctx, GGML_TYPE_F32, w->ne[1]));
    const bool ok = ggml_backend_supports_op(backend, mm) && ggml_backend_supports_op(backend, add);
    if (ok && (hd == 32 || hd == 64)) {
        ggml_tensor * tq = ggml_new_tensor_4d(pctx, GGML_TYPE_F16, hd, 32, 1, 1);
        ggml_tensor * tm = ggml_new_tensor_4d(pctx, GGML_TYPE_F16, 32, 1, 1, 1);
        mask_1d_out = ggml_backend_supports_op(backend, ggml_flash_attn_ext(pctx, tq, tq, tq, tm, 1.0f, 0.0f, 0.0f));
    }
    ggml_free(pctx);
    return ok;
}

ggml_tensor * layer_norm(ggml_context * ctx, ggml_tensor * x, ggml_tensor * w, float eps) {
    ggml_tensor * n = ggml_norm(ctx, x, eps);
    return w ? ggml_mul(ctx, n, w) : n;
}

ggml_tensor * noble(ggml_context * ctx, ggml_tensor * x, const ModernProstNoble & n, bool f16 = false,
                    ggml_tensor * residual = nullptr) {
    GGML_ASSERT(residual != x);
    const bool out_f16 = f16 && (residual == nullptr || residual->type == GGML_TYPE_F16);
    if (n.linear_up != nullptr && n.w_down != nullptr) {
        ggml_tensor * h = mp_mul_mat(ctx, n.w_down, x, f16);
        h = ggml_cos(ctx, ggml_add(ctx, h, n.phi1));
        h = mp_mul_mat(ctx, n.m, h, f16);
        h = ggml_cos(ctx, ggml_add(ctx, h, n.phi2));
        ggml_tensor * xh = ggml_concat(ctx, x, h, 0);
        ggml_tensor * y = mp_mul_mat(ctx, n.linear_up, xh, out_f16);
        return residual != nullptr ? ggml_add_inplace(ctx, residual, y) : y;
    }
    ggml_tensor * base = mp_mul_mat(ctx, n.linear, x, out_f16);
    if (residual != nullptr) {
        base = ggml_add_inplace(ctx, residual, base);
    }
    if (n.w_down == nullptr) {
        return base;
    }
    ggml_tensor * h = mp_mul_mat(ctx, n.w_down, x, f16);
    h = ggml_cos(ctx, ggml_add(ctx, h, n.phi1));
    h = mp_mul_mat(ctx, n.m, h, f16);
    h = ggml_cos(ctx, ggml_add(ctx, h, n.phi2));
    return ggml_add_inplace(ctx, base, mp_mul_mat(ctx, n.w_up, h, out_f16));
}

}


static bool g_mp_verbose = false;
static void mp_quiet_log(ggml_log_level level, const char * text, void *) {
    if (g_mp_verbose || level >= GGML_LOG_LEVEL_WARN) {
        fputs(text, stderr);
    }
}

ModernProstModel::ModernProstModel(const std::string & gguf_path, const std::string & device, bool verbose) {
    g_mp_verbose = verbose;
    ggml_log_set(mp_quiet_log, nullptr);
    ggml_context * meta = nullptr;
    gguf_init_params gp = {  true,  &meta };
    gguf = gguf_init_from_file(gguf_path.c_str(), gp);
    if (gguf == nullptr) {
        fail("ModernProst: cannot read gguf: " + gguf_path);
    }

    auto u32 = [&](const char * k) {
        const int i = gguf_find_key(gguf, k);
        if (i < 0) fail(std::string("ModernProst: missing key ") + k);
        return gguf_get_val_u32(gguf, i);
    };
    auto f32 = [&](const char * k) {
        const int i = gguf_find_key(gguf, k);
        if (i < 0) fail(std::string("ModernProst: missing key ") + k);
        return gguf_get_val_f32(gguf, i);
    };

    hp.n_layer        = u32("modernprost.block_count");
    hp.n_embd         = u32("modernprost.embedding_length");
    hp.n_head         = u32("modernprost.attention.head_count");
    hp.head_dim       = u32("modernprost.attention.key_length");
    hp.n_ff           = u32("modernprost.feed_forward_length");
    hp.sliding_window = u32("modernprost.sliding_window");
    hp.noble_rank     = u32("modernprost.noble_rank");
    hp.rope_global    = f32("modernprost.global_rope_theta");
    hp.rope_local     = f32("modernprost.local_rope_theta");
    hp.eps            = f32("modernprost.attention.layer_norm_epsilon");

    {
        const int i = gguf_find_key(gguf, "modernprost.attn_layer_types");
        if (i < 0) fail("ModernProst: missing attn_layer_types");
        if (gguf_get_arr_type(gguf, i) != GGUF_TYPE_INT32 || gguf_get_arr_n(gguf, i) != hp.n_layer) {
            fail("ModernProst: attn_layer_types must hold one int32 per layer");
        }
        const int32_t * d = (const int32_t *) gguf_get_arr_data(gguf, i);
        hp.layer_is_sliding.assign(d, d + gguf_get_arr_n(gguf, i));
    }
    {
        const int i = gguf_find_key(gguf, "modernprost.vocab");
        if (i < 0) fail("ModernProst: missing vocab");
        for (size_t j = 0; j < gguf_get_arr_n(gguf, i); ++j) {
            vocab[gguf_get_arr_str(gguf, i, j)] = (int32_t) j;
        }
    }

    ggml_backend_dev_t dev = nullptr;
    if (device.empty() || device == "cpu" || device == "CPU") {
        backend = ggml_backend_cpu_init();
        gpu = false;
    } else {
        dev = ggml_backend_dev_by_name(device.c_str());
        if (dev == nullptr) fail("ModernProst: no ggml device named " + device);
        backend = ggml_backend_dev_init(dev, nullptr);
        if (backend == nullptr) fail("ModernProst: cannot init backend for " + device);
        gpu = true;
    }

    const bool fast_f16_cpu = ggml_cpu_has_avx512()
        || (ggml_cpu_has_avx2() && ggml_cpu_has_fma() && ggml_cpu_has_f16c())
        || ggml_cpu_has_neon();
    const bool upcast_1d = !gpu;
    const bool upcast_2d = !gpu && !fast_f16_cpu;
    const int n_tensors = gguf_get_n_tensors(gguf);
    ggml_init_params ip = { ggml_tensor_overhead() * (n_tensors + 2 * (int) hp.n_layer + 4), nullptr, true };
    ctx_w = ggml_init(ip);
    bool all_same_type = true;
    for (int i = 0; i < n_tensors; ++i) {
        const char * name = gguf_get_tensor_name(gguf, i);
        ggml_tensor * src  = ggml_get_tensor(meta, name);
        // the loader and the weight folding below read F32 and F16 only
        if (src->type != GGML_TYPE_F32 && src->type != GGML_TYPE_F16) {
            fail(std::string("ModernProst: tensor ") + name + " has type " + ggml_type_name(src->type) + ", only F32 and F16 models are supported");
        }
        const bool upcast = (src->ne[1] == 1) ? upcast_1d : upcast_2d;
        const ggml_type t = (upcast && src->type == GGML_TYPE_F16) ? GGML_TYPE_F32 : src->type;
        if (t != src->type) {
            all_same_type = false;
        }
        ggml_tensor * dst  = ggml_new_tensor(ctx_w, t, GGML_MAX_DIMS, src->ne);
        ggml_set_name(dst, name);
    }
    ggml_free(meta);

    tok_embd   = need(ctx_w, "tok_embd.weight");
    embd_norm  = need(ctx_w, "embd_norm.weight");
    final_norm = need(ctx_w, "final_norm.weight");
    head_3di   = need(ctx_w, "head_3di.weight");
    head_12st  = need(ctx_w, "head_12st.weight");
    if (head_3di->ne[0] != (int64_t) hp.n_embd || head_3di->ne[1] != 20 || head_12st->ne[0] != (int64_t) hp.n_embd || head_12st->ne[1] != 12) {
        fail("ModernProst: the output heads must predict 20 3Di and 12 12-state states");
    }
    if (hp.n_head * hp.head_dim != hp.n_embd) {
        fail("ModernProst: head_count x key_length must equal embedding_length");
    }
    if (tok_embd->ne[0] != (int64_t) hp.n_embd || tok_embd->ne[1] < (int64_t) vocab.size()) {
        fail("ModernProst: tok_embd must hold an embedding_length row for every vocab entry");
    }
    if (vocab.find("<unk>") == vocab.end()) {
        fail("ModernProst: vocab has no <unk>");
    }
    layers.resize(hp.n_layer);
    for (uint32_t il = 0; il < hp.n_layer; ++il) {
        const std::string b = "blk." + std::to_string(il) + ".";
        ModernProstLayer & L = layers[il];
        L.attn_norm = il == 0 ? nullptr : need(ctx_w, b + "attn_norm.weight");
        L.mlp_norm  = need(ctx_w, b + "mlp_norm.weight");
        L.ffn_up    = need(ctx_w, b + "ffn_up.weight");
        L.ffn_down  = need(ctx_w, b + "ffn_down.weight");
        L.qkv.linear = need(ctx_w, b + "attn_qkv.weight");
        L.out.linear = need(ctx_w, b + "attn_out.weight");
        const int64_t n_embd = hp.n_embd;
        if (L.qkv.linear->ne[0] != n_embd || L.qkv.linear->ne[1] != 3 * n_embd
            || L.out.linear->ne[0] != n_embd || L.out.linear->ne[1] != n_embd) {
            fail("ModernProst: unexpected shape of " + b + "attn_qkv.weight or " + b + "attn_out.weight");
        }
        for (int k = 0; k < 2; ++k) {
            ModernProstNoble & n = k == 0 ? L.qkv : L.out;
            const std::string t = k == 0 ? "qkv" : "out";
            n.w_down = need(ctx_w, b + "noble_" + t + "_down.weight");
            n.w_up   = need(ctx_w, b + "noble_" + t + "_up.weight");
            n.m      = need(ctx_w, b + "noble_" + t + "_M");
            n.omega1 = need(ctx_w, b + "noble_" + t + "_omega1");
            n.phi1   = need(ctx_w, b + "noble_" + t + "_phi1");
            n.omega2 = need(ctx_w, b + "noble_" + t + "_omega2");
            n.phi2   = need(ctx_w, b + "noble_" + t + "_phi2");
        }
    }

    // plan norm and NoBLE frequency folding on host before upload (single GPU copy)
    struct FoldSpec { const ggml_tensor * in_s = nullptr; const ggml_tensor * out_s = nullptr; };
    std::map<const ggml_tensor *, FoldSpec> folds;
    for (const ModernProstLayer & L : layers) {
        if (L.attn_norm) {
            folds[L.qkv.linear].in_s = L.attn_norm;
            if (L.qkv.w_down) {
                folds[L.qkv.w_down].in_s = L.attn_norm;
            }
        }
        folds[L.ffn_up].in_s = L.mlp_norm;
        for (const ModernProstNoble * n : { &L.qkv, &L.out }) {
            if (n->w_down == nullptr) {
                continue;
            }
            folds[n->w_down].out_s = n->omega1;
            folds[n->m].out_s      = n->omega2;
        }
    }
    folds[head_3di].in_s  = final_norm;
    folds[head_12st].in_s = final_norm;

    const size_t data_off = gguf_get_data_offset(gguf);
    const bool cpu_mmap = !gpu && all_same_type;
    {
        int fd = open(gguf_path.c_str(), O_RDONLY);
        if (fd < 0) {
            fail("ModernProst: cannot open " + gguf_path);
        }
        struct stat st;
        if (fstat(fd, &st) != 0) {
            close(fd);
            fail("ModernProst: cannot stat " + gguf_path);
        }
        map_size = (size_t) st.st_size;
        map = mmap(nullptr, map_size, cpu_mmap ? (PROT_READ | PROT_WRITE) : PROT_READ,
                   cpu_mmap ? MAP_PRIVATE : MAP_SHARED, fd, 0);
        close(fd);
        if (map == MAP_FAILED) {
            map = nullptr;
            fail("ModernProst: mmap failed for " + gguf_path);
        }
    }

    auto decode_f32 = [](const void * src, ggml_type stype, int64_t ne, std::vector<float> & out) {
        out.resize((size_t) ne);
        if (stype == GGML_TYPE_F32) {
            memcpy(out.data(), src, (size_t) ne * sizeof(float));
        } else {
            ggml_fp16_to_fp32_row((const ggml_fp16_t *) src, out.data(), ne);
        }
    };
    auto read_scale = [&](const ggml_tensor * t, std::vector<float> & out) {
        const int64_t idx = gguf_find_tensor(gguf, ggml_get_name(t));
        decode_f32((const char *) map + data_off + gguf_get_tensor_offset(gguf, idx),
                   gguf_get_tensor_type(gguf, idx), ggml_nelements(t), out);
    };

    std::vector<float> w, s_in, s_out;
    std::vector<ggml_fp16_t> h;
    auto prepare_tensor = [&](ggml_tensor * dst, const void * src, ggml_type stype, const FoldSpec * fs) -> const char * {
        decode_f32(src, stype, ggml_nelements(dst), w);
        if (fs != nullptr) {
            const int64_t n_in = dst->ne[0], n_out = ggml_nelements(dst) / n_in;
            if (fs->in_s) {
                read_scale(fs->in_s, s_in);
            }
            if (fs->out_s) {
                read_scale(fs->out_s, s_out);
            }
            if ((fs->in_s && (int64_t) s_in.size() != n_in) || (fs->out_s && (int64_t) s_out.size() != n_out)) {
                fail(std::string("ModernProst: cannot fold scale into ") + ggml_get_name(dst));
            }
            for (int64_t o = 0; o < n_out; ++o) {
                const float so = fs->out_s ? s_out[o] : 1.0f;
                float * row = w.data() + o * n_in;
                for (int64_t i = 0; i < n_in; ++i) {
                    row[i] = (fs->in_s ? row[i] * s_in[i] : row[i]) * so;
                }
            }
        }
        if (dst->type == GGML_TYPE_F16) {
            h.resize(w.size());
            ggml_fp32_to_fp16_row(w.data(), h.data(), (int64_t) w.size());
            return (const char *) h.data();
        }
        return (const char *) w.data();
    };

    if (cpu_mmap) {
        buf_w = ggml_backend_cpu_buffer_from_ptr((char *) map + data_off, map_size - data_off);
        if (buf_w == nullptr) {
            fail("ModernProst: cannot bind mmap weights");
        }
        for (int i = 0; i < n_tensors; ++i) {
            ggml_tensor * dst = ggml_get_tensor(ctx_w, gguf_get_tensor_name(gguf, i));
            ggml_backend_tensor_alloc(buf_w, dst, (char *) map + data_off + gguf_get_tensor_offset(gguf, i));
        }
        for (const auto & kv : folds) {
            ggml_tensor * W = const_cast<ggml_tensor *>(kv.first);
            memcpy(W->data, prepare_tensor(W, W->data, W->type, &kv.second), ggml_nbytes(W));
        }
    } else {
        std::unordered_set<const ggml_tensor *> skip_alloc;
        for (ModernProstLayer & L : layers) {
            for (ModernProstNoble * np : { &L.qkv, &L.out }) {
                if (np->w_up != nullptr && np->w_down != nullptr && np->linear != nullptr &&
                        np->linear->type == np->w_up->type && np->linear->ne[1] == np->w_up->ne[1] &&
                        np->linear->ne[2] == 1 && np->linear->ne[3] == 1 &&
                        np->w_up->ne[2] == 1 && np->w_up->ne[3] == 1) {
                    np->linear_up = ggml_new_tensor_2d(ctx_w, np->linear->type, np->linear->ne[0] + np->w_up->ne[0], np->linear->ne[1]);
                    skip_alloc.insert(np->linear);
                    skip_alloc.insert(np->w_up);
                    // Mark with non-null sentinel so ggml_backend_alloc_ctx_tensors skips allocating VRAM for replaced weights.
                    np->linear->data = (void *) 1;
                    np->w_up->data   = (void *) 1;
                }
            }
        }
        buf_w = ggml_backend_alloc_ctx_tensors(ctx_w, backend);
        for (const ggml_tensor * t : skip_alloc) {
            const_cast<ggml_tensor *>(t)->data = nullptr;
        }
        if (buf_w == nullptr) {
            fail("ModernProst: cannot allocate weights");
        }
        ggml_backend_buffer_type_t host_buft = dev ? ggml_backend_dev_host_buffer_type(dev) : nullptr;
        const size_t chunk = 64u << 20;
        ggml_backend_buffer_t stage = host_buft ? ggml_backend_buft_alloc_buffer(host_buft, chunk) : nullptr;
        char * sbuf = stage ? (char *) ggml_backend_buffer_get_base(stage) : nullptr;
        auto upload_tensor = [&](ggml_tensor * dst, const char * ptr, size_t nb) {
            if (!sbuf) {
                ggml_backend_tensor_set(dst, ptr, 0, nb);
            } else {
                for (size_t done = 0; done < nb; done += chunk) {
                    const size_t n = std::min(chunk, nb - done);
                    memcpy(sbuf, ptr + done, n);
                    ggml_backend_tensor_set(dst, sbuf, done, n);
                }
            }
        };
        auto load_tensor_data = [&](ggml_tensor * dst, int64_t idx) -> const char * {
            const ggml_type stype = gguf_get_tensor_type(gguf, idx);
            const char * src = (const char *) map + data_off + gguf_get_tensor_offset(gguf, idx);
            auto fit = folds.find(dst);
            return (fit == folds.end() && stype == dst->type)
                ? src : prepare_tensor(dst, src, stype, fit != folds.end() ? &fit->second : nullptr);
        };
        for (int i = 0; i < n_tensors; ++i) {
            ggml_tensor * dst = ggml_get_tensor(ctx_w, gguf_get_tensor_name(gguf, i));
            if (!skip_alloc.count(dst)) {
                upload_tensor(dst, load_tensor_data(dst, i), ggml_nbytes(dst));
            }
        }
        std::vector<char> b_base, b_cat;
        for (const ModernProstLayer & L : layers) {
            for (const ModernProstNoble * np : { &L.qkv, &L.out }) {
                if (np->linear_up == nullptr) {
                    continue;
                }
                const int64_t M = np->linear->ne[1], D = np->linear->ne[0], R = np->w_up->ne[0];
                const size_t es = ggml_type_size(np->linear->type);
                const char * ptr_l = load_tensor_data(np->linear, gguf_find_tensor(gguf, ggml_get_name(np->linear)));
                b_base.assign(ptr_l, ptr_l + (size_t) M * D * es);
                const char * ptr_u = load_tensor_data(np->w_up, gguf_find_tensor(gguf, ggml_get_name(np->w_up)));
                b_cat.resize((size_t) M * (D + R) * es);
                for (int64_t o = 0; o < M; ++o) {
                    memcpy(b_cat.data() + o * (D + R) * es,       b_base.data() + o * D * es, (size_t) D * es);
                    memcpy(b_cat.data() + (o * (D + R) + D) * es, ptr_u         + o * R * es, (size_t) R * es);
                }
                upload_tensor(np->linear_up, b_cat.data(), b_cat.size());
            }
        }
        if (stage) {
            ggml_backend_buffer_free(stage);
        }
        munmap(map, map_size);
        map = nullptr;
        map_size = 0;
    }
    if (gpu && !layers.empty()) {
        ggml_tensor * w0 = layers[0].qkv.linear_up ? layers[0].qkv.linear_up : layers[0].qkv.linear;
        act16 = backend_supports_f16_act(backend, w0, (int64_t) hp.head_dim, mask_1d);
    }
}

ModernProstModel::~ModernProstModel() {
    if (buf_w)   ggml_backend_buffer_free(buf_w);
    if (ctx_w)   ggml_free(ctx_w);
    if (backend) ggml_backend_free(backend);
    if (map)     munmap(map, map_size);
    if (gguf)    gguf_free(gguf);
}


ModernProst::ModernProst(ModernProstModel & m, int threads) : model(m), n_threads(threads) {
    if (ggml_backend_is_cpu(model.backend)) {
        backend = ggml_backend_cpu_init();
        own_backend = true;
    } else {
        backend = model.backend;
    }
}

ModernProst::~ModernProst() {
    for (auto & kv : cache) {
        if (kv.second.galloc) ggml_gallocr_free(kv.second.galloc);
        if (kv.second.ctx)    ggml_free(kv.second.ctx);
    }
    if (own_backend) ggml_backend_free(backend);
}

int ModernProst::bucket_for(int n) const {
    int step = model.gpu ? 32 : 8;
    const int limit = model.gpu ? 8 : 32;
    while (step * limit < n) {
        step *= 2;
    }
    return ((n + step - 1) / step) * step;
}

std::vector<int32_t> ModernProst::tokenize(const std::string & aa) const {
    std::vector<int32_t> ids;
    ids.reserve(aa.size());
    auto unk = model.vocab.find("<unk>");
    const int32_t unk_id = unk == model.vocab.end() ? 2 : unk->second;
    for (char c : aa) {
        char up = (char) toupper((unsigned char) c);
        auto it = model.vocab.find(std::string(1, up));
        ids.push_back(it == model.vocab.end() ? unk_id : it->second);
    }
    return ids;
}

ggml_cgraph * ModernProst::build_graph(ModernProst::Cached & c, int n_tokens, int n_seq) {
    ggml_context * ctx = c.ctx;
    const ModernProstHparams & hp = model.hp;
    const int n_embd    = (int) hp.n_embd;
    const int n_head    = (int) hp.n_head;
    const int head_dim  = (int) hp.head_dim;
    const float kq_scale = 1.0f / sqrtf((float) head_dim);

    ggml_cgraph * gf = ggml_new_graph_custom(ctx, 8192, false);

    const int n_tot = n_tokens * n_seq;
    c.inp_tokens = ggml_new_tensor_1d(ctx, GGML_TYPE_I32, n_tot);
    ggml_set_input(c.inp_tokens);
    c.inp_pos = ggml_new_tensor_1d(ctx, GGML_TYPE_I32, n_tot);
    ggml_set_input(c.inp_pos);
    const int hd = (int) hp.head_dim;
    const bool hd_ok = (hd == 32 || hd == 64 || hd == 80 || hd == 96 || hd == 112
                        || hd == 128 || hd == 192 || hd == 256);
    const bool use_flash = hd_ok;
    const bool act16 = model.act16 && use_flash;
    const ggml_type mtype = use_flash ? GGML_TYPE_F16 : GGML_TYPE_F32;
    c.mask_f16 = use_flash;
    const bool use_mask_1d = act16 && model.mask_1d && hp.sliding_window > 0;
    if (use_mask_1d) {
        c.mask_full = ggml_new_tensor_4d(ctx, mtype, n_tokens, 1, 1, n_seq);
        ggml_set_input(c.mask_full);
        c.mask_slide = nullptr;
    } else {
        c.mask_full = ggml_new_tensor_4d(ctx, mtype, n_tokens, n_tokens, 1, n_seq);
        ggml_set_input(c.mask_full);
        c.mask_slide = ggml_new_tensor_4d(ctx, mtype, n_tokens, n_tokens, 1, n_seq);
        ggml_set_input(c.mask_slide);
    }

    ggml_tensor * cur = ggml_get_rows(ctx, model.tok_embd, c.inp_tokens);
    cur = layer_norm(ctx, cur, model.embd_norm, hp.eps);

    bool use_f16_fa = act16;
    for (uint32_t il = 0; il < hp.n_layer; ++il) {
        const ModernProstLayer & L = model.layers[il];
        const bool sliding = model.hp.layer_is_sliding[il] != 0;

        ggml_tensor * residual = cur;
        ggml_tensor * x = L.attn_norm ? ggml_norm(ctx, cur, hp.eps) : cur;
        if (act16) {
            x = ggml_cast(ctx, x, GGML_TYPE_F16);
        }

        ggml_tensor * qkv = noble(ctx, x, L.qkv, act16);
        const float theta = sliding ? hp.rope_local : hp.rope_global;
        ggml_tensor * q, * k, * v;
        if (use_flash) {
            const size_t es = ggml_element_size(qkv);
            ggml_tensor * qk = ggml_view_3d(ctx, qkv, head_dim, 2 * n_head, n_tot,
                                            head_dim * es, qkv->nb[1], 0);
            if (act16) {
                qk = ggml_rope_ext_inplace(ctx, qk, c.inp_pos, nullptr, head_dim, GGML_ROPE_TYPE_NEOX,
                                           0, theta, 1.0f, 0.0f, 1.0f, 32.0f, 1.0f);
            } else {
                qk = ggml_rope_ext(ctx, qk, c.inp_pos, nullptr, head_dim, GGML_ROPE_TYPE_NEOX,
                                   0, theta, 1.0f, 0.0f, 1.0f, 32.0f, 1.0f);
            }
            const size_t qes = ggml_element_size(qk);
            q = ggml_view_4d(ctx, qk, head_dim, n_head, n_tokens, n_seq,
                             head_dim * qes, qk->nb[2], qk->nb[2] * n_tokens, 0);
            k = ggml_view_4d(ctx, qk, head_dim, n_head, n_tokens, n_seq,
                             head_dim * qes, qk->nb[2], qk->nb[2] * n_tokens,
                             (size_t) n_head * head_dim * qes);
            v = ggml_view_4d(ctx, qkv, head_dim, n_head, n_tokens, n_seq,
                             head_dim * es, qkv->nb[1], qkv->nb[1] * n_tokens, 2ull * n_embd * es);
        } else {
            q = ggml_view_2d(ctx, qkv, n_embd, n_tot, qkv->nb[1], 0);
            k = ggml_view_2d(ctx, qkv, n_embd, n_tot, qkv->nb[1], 1ull * n_embd * ggml_element_size(qkv));
            v = ggml_view_2d(ctx, qkv, n_embd, n_tot, qkv->nb[1], 2ull * n_embd * ggml_element_size(qkv));
            q = ggml_reshape_3d(ctx, ggml_cont(ctx, q), head_dim, n_head, n_tot);
            k = ggml_reshape_3d(ctx, ggml_cont(ctx, k), head_dim, n_head, n_tot);
            q = ggml_rope_ext(ctx, q, c.inp_pos, nullptr, head_dim, GGML_ROPE_TYPE_NEOX,
                              0, theta, 1.0f, 0.0f, 1.0f, 32.0f, 1.0f);
            k = ggml_rope_ext(ctx, k, c.inp_pos, nullptr, head_dim, GGML_ROPE_TYPE_NEOX,
                              0, theta, 1.0f, 0.0f, 1.0f, 32.0f, 1.0f);
        }

        ggml_tensor * kqv;
        ggml_tensor * mask = (sliding && c.mask_slide) ? c.mask_slide : c.mask_full;
        if (use_flash) {
            ggml_tensor * qp = ggml_permute(ctx, q, 0, 2, 1, 3);
            ggml_tensor * kp = ggml_permute(ctx, k, 0, 2, 1, 3);
            ggml_tensor * vp = ggml_permute(ctx, v, 0, 2, 1, 3);
            kqv = ggml_flash_attn_ext(ctx, (act16 && !use_f16_fa) ? ggml_cast(ctx, qp, GGML_TYPE_F32) : qp, kp, vp, mask, kq_scale, 0.0f, 0.0f);
            if (il == 0 && use_f16_fa && !ggml_backend_supports_op(backend, kqv)) {
                use_f16_fa = false;
                kqv = ggml_flash_attn_ext(ctx, ggml_cast(ctx, qp, GGML_TYPE_F32), kp, vp, mask, kq_scale, 0.0f, 0.0f);
            }
            if (sliding && hp.sliding_window > 0) {
                ggml_flash_attn_ext_set_sliding_window(kqv, (int32_t) hp.sliding_window);
            }
            kqv = ggml_reshape_2d(ctx, kqv, n_embd, n_tot);
        } else {
            q = ggml_reshape_4d(ctx, q, head_dim, n_head, n_tokens, n_seq);
            k = ggml_reshape_4d(ctx, k, head_dim, n_head, n_tokens, n_seq);
            ggml_tensor * qp = ggml_permute(ctx, q, 0, 2, 1, 3);
            ggml_tensor * kp = ggml_cont(ctx, ggml_permute(ctx, k, 0, 2, 1, 3));
            ggml_tensor * kq = mp_mul_mat(ctx, kp, qp);
            kq = ggml_soft_max_ext(ctx, kq, mask, kq_scale, 0.0f);
            ggml_tensor * v4 = ggml_reshape_4d(ctx, ggml_cont(ctx, v), head_dim, n_head, n_tokens, n_seq);
            ggml_tensor * vt = ggml_cont(ctx, ggml_permute(ctx, v4, 1, 2, 0, 3));
            kqv = mp_mul_mat(ctx, vt, kq);
            kqv = ggml_cont_2d(ctx, ggml_permute(ctx, kqv, 0, 2, 1, 3), n_embd, n_tot);
        }

        if (act16 && kqv->type != GGML_TYPE_F16) {
            kqv = ggml_cast(ctx, kqv, GGML_TYPE_F16);
        }
        cur = noble(ctx, kqv, L.out, act16, residual);

        ggml_tensor * res2 = cur;
        ggml_tensor * h = ggml_norm(ctx, cur, hp.eps);
        if (act16) {
            h = ggml_cast(ctx, h, GGML_TYPE_F16);
        }
        h = mp_mul_mat(ctx, L.ffn_up, h, act16);
        h = ggml_swiglu_swapped(ctx, h);
        cur = ggml_add_inplace(ctx, res2, mp_mul_mat(ctx, L.ffn_down, h));
    }

    cur = ggml_norm(ctx, cur, hp.eps);
    c.out_3di  = mp_mul_mat(ctx, model.head_3di,  cur);
    c.out_12st = mp_mul_mat(ctx, model.head_12st, cur);
    ggml_set_output(c.out_3di);
    ggml_set_output(c.out_12st);
    ggml_build_forward_expand(gf, c.out_3di);
    ggml_build_forward_expand(gf, c.out_12st);
    return gf;
}

// keep: the graph of the batch still computing, which must not be freed
ModernProst::Cached * ModernProst::get_graph(int n_tokens, int n_seq, int slot, const Cached * keep) {
    auto key = std::make_tuple(n_tokens, n_seq, slot);
    auto it = cache.find(key);
    if (it != cache.end()) {
        return &it->second;
    }
    if (cache_bytes() > cache_budget) {
        evict_except(keep);
    }
    Cached c;
    c.n_tokens = n_tokens;
    c.n_seq = n_seq;
    const size_t mem = ggml_tensor_overhead() * 8192 + ggml_graph_overhead_custom(8192, false);
    ggml_init_params ip = { mem, nullptr, true };
    c.ctx = ggml_init(ip);
    c.gf = build_graph(c, n_tokens, n_seq);
    for (int i = 0; i < ggml_graph_n_nodes(c.gf); ++i) {
        const ggml_tensor * t = ggml_graph_node(c.gf, i);
        if (!ggml_backend_supports_op(backend, t)) {
            std::string why;
            if (t->op == GGML_OP_FLASH_ATTN_EXT) {
                why = " for head size " + std::to_string(model.hp.head_dim) + " (CUDA/HIP builds have FlashAttention for head sizes 32 and 64 only)";
            }
            fail(std::string("ModernProst: ") + ggml_backend_name(backend) + " cannot run " + ggml_op_desc(t) + why);
        }
    }
    c.galloc = ggml_gallocr_new(ggml_backend_get_default_buffer_type(backend));
    bool ok = ggml_gallocr_reserve(c.galloc, c.gf);
    if (!ok && evict_except(keep)) {
        // out of memory: retry once without the other cached graphs
        ggml_gallocr_free(c.galloc);
        c.galloc = ggml_gallocr_new(ggml_backend_get_default_buffer_type(backend));
        ok = ggml_gallocr_reserve(c.galloc, c.gf);
    }
    if (!ok || !ggml_gallocr_alloc_graph(c.galloc, c.gf)) {
        ggml_gallocr_free(c.galloc);
        ggml_free(c.ctx);
        return nullptr;
    }
    auto res = cache.emplace(key, c);
    return &res.first->second;
}

// frees every cached graph except keep; returns whether it freed any
bool ModernProst::evict_except(const Cached * keep) {
    bool freed = false;
    for (auto it = cache.begin(); it != cache.end();) {
        if (&it->second == keep) {
            ++it;
            continue;
        }
        if (it->second.galloc) ggml_gallocr_free(it->second.galloc);
        if (it->second.ctx)    ggml_free(it->second.ctx);
        it = cache.erase(it);
        freed = true;
    }
    return freed;
}

size_t ModernProst::cache_bytes() const {
    size_t bytes = 0;
    for (const auto & kv : cache) {
        if (kv.second.galloc) bytes += ggml_gallocr_get_buffer_size(kv.second.galloc, 0);
    }
    return bytes;
}

void ModernProst::clear_cache() {
    for (auto & kv : cache) {
        if (kv.second.galloc) ggml_gallocr_free(kv.second.galloc);
        if (kv.second.ctx)    ggml_free(kv.second.ctx);
    }
    cache.clear();
}

bool ModernProst::stage(const std::vector<std::string> & seqs, Staged & st, int slot, const Cached * keep) {
    st.B = (int) seqs.size();
    if (st.B == 0) return false;
    st.ids.assign(st.B, {});
    int maxlen = 0;
    for (int b = 0; b < st.B; ++b) {
        st.ids[b] = tokenize(seqs[b]);
        maxlen = std::max(maxlen, (int) st.ids[b].size());
    }
    if (maxlen == 0) return false;
    st.n = bucket_for(maxlen);
    const int n = st.n, B = st.B;

    st.c = get_graph(n, B, slot, keep);
    if (st.c == nullptr) return false;

    const size_t tot = (size_t) n * B;
    st.tok.assign(tot, 0);
    st.pos.resize(tot);
    for (int b = 0; b < B; ++b) {
        for (int i = 0; i < n; ++i) {
            const size_t o = (size_t) b * n + i;
            st.tok[o] = i < (int) st.ids[b].size() ? st.ids[b][i] : 0;
            st.pos[o] = i;
        }
    }

    if (st.c->mask_f16 && st.c->mask_slide == nullptr) {
        st.m16f.resize(tot);
        const uint16_t zero = (uint16_t) ggml_fp32_to_fp16(0.0f);
        const uint16_t ninf = (uint16_t) ggml_fp32_to_fp16(-INFINITY);
        for (int b = 0; b < B; ++b) {
            const int L = (int) st.ids[b].size();
            uint16_t * row = st.m16f.data() + (size_t) b * n;
            std::fill(row, row + L, zero);
            std::fill(row + L, row + n, ninf);
        }
        return true;
    }

    const int w = (int) model.hp.sliding_window;
    auto build = [&](auto * pf, auto * psl, auto zero, auto ninf) {
        for (int b = 0; b < B; ++b) {
            const int L = (int) st.ids[b].size();
            for (int i = 0; i < n; ++i) {
                auto * rf = pf  + ((size_t) b * n + i) * n;
                auto * rs = psl + ((size_t) b * n + i) * n;
                std::fill(rf, rf + L, zero);
                std::fill(rf + L, rf + n, ninf);
                rf[i] = zero;
                std::fill(rs, rs + n, ninf);
                const int lo = std::max(0, i - w), hi = std::min(L - 1, i + w);
                if (lo <= hi) std::fill(rs + lo, rs + hi + 1, zero);
                rs[i] = zero;
            }
        }
    };
    if (st.c->mask_f16) {
        st.m16f.resize(tot * n); st.m16s.resize(tot * n);
        build(st.m16f.data(), st.m16s.data(), (uint16_t) ggml_fp32_to_fp16(0.0f), (uint16_t) ggml_fp32_to_fp16(-INFINITY));
    } else {
        st.m32f.resize(tot * n); st.m32s.resize(tot * n);
        build(st.m32f.data(), st.m32s.data(), 0.0f, -INFINITY);
    }
    return true;
}

bool ModernProst::upload(Staged & st) {
    Cached * c = st.c;
    ggml_backend_tensor_set_async(backend, c->inp_tokens, st.tok.data(), 0, st.tok.size() * sizeof(int32_t));
    ggml_backend_tensor_set_async(backend, c->inp_pos,    st.pos.data(), 0, st.pos.size() * sizeof(int32_t));
    if (c->mask_f16 && c->mask_slide == nullptr) {
        ggml_backend_tensor_set_async(backend, c->mask_full, st.m16f.data(), 0, st.m16f.size() * sizeof(uint16_t));
        return true;
    }
    if (c->mask_f16) {
        ggml_backend_tensor_set_async(backend, c->mask_full,  st.m16f.data(), 0, st.m16f.size() * sizeof(uint16_t));
        ggml_backend_tensor_set_async(backend, c->mask_slide, st.m16s.data(), 0, st.m16s.size() * sizeof(uint16_t));
    } else {
        ggml_backend_tensor_set_async(backend, c->mask_full,  st.m32f.data(), 0, st.m32f.size() * sizeof(float));
        ggml_backend_tensor_set_async(backend, c->mask_slide, st.m32s.data(), 0, st.m32s.size() * sizeof(float));
    }
    return true;
}

bool ModernProst::compute_async(Staged & st) {
    if (own_backend) {
        ggml_backend_cpu_set_n_threads(backend, n_threads);
    }
    const bool ok = ggml_backend_graph_compute_async(backend, st.c->gf) == GGML_STATUS_SUCCESS;
    return ok;
}

bool ModernProst::collect(Staged & st, std::vector<std::vector<float>> & logits_3di,
                          std::vector<std::vector<float>> & logits_12st) {
    ggml_backend_synchronize(backend);
    const size_t tot = (size_t) st.n * st.B;
    std::vector<float> a3(tot * 20), a12(tot * 12);
    ggml_backend_tensor_get(st.c->out_3di,  a3.data(),  0, a3.size()  * sizeof(float));
    ggml_backend_tensor_get(st.c->out_12st, a12.data(), 0, a12.size() * sizeof(float));
    logits_3di.assign(st.B, {});
    logits_12st.assign(st.B, {});
    for (int b = 0; b < st.B; ++b) {
        const size_t L = st.ids[b].size();
        const size_t o = (size_t) b * st.n;
        logits_3di[b].assign (a3.begin()  + o * 20, a3.begin()  + (o + L) * 20);
        logits_12st[b].assign(a12.begin() + o * 12, a12.begin() + (o + L) * 12);
    }
    return true;
}


namespace {

const float BACKPROB_3DI[20] = {
    0.0489372f, 0.0306991f, 0.101049f,  0.0329671f, 0.0276149f,
    0.0416262f, 0.0452521f, 0.030876f,  0.0297251f, 0.0607036f,
    0.0150238f, 0.0215826f, 0.0783843f, 0.0512926f, 0.0264886f,
    0.0610702f, 0.0201311f, 0.215998f,  0.0310265f, 0.0295417f
};
const float BACKPROB_12ST[20] = {
    0.0412689151029924f, 0.0231671389192358f, 0.0599445079508294f,
    0.0796249244089918f, 0.113519805597932f,  0.0845763487053319f,
    0.124117111554957f,  0.105288913376871f,  0.150162613848461f,
    0.0882703257027577f, 0.0471395802906669f, 0.082901814540972f,
    1e-06f, 1e-06f, 1e-06f, 1e-06f, 1e-06f, 1e-06f, 1e-06f, 1e-06f
};
const float BIT_FACTOR = 8.0f;

void logits_to_record(const float * logits, size_t len, int k,
                      const float * bg, std::vector<uint8_t> & out) {
    out.resize(len * 25);
    float log2_bg[20];
    for (int i = 0; i < k; ++i) {
        log2_bg[i] = log2f(bg[i]);
    }
    constexpr float LOG2E = 1.4426950408889634f;
    float e[20];
    for (size_t t = 0; t < len; ++t) {
        const float * l = logits + t * k;
        float mx = l[0];
        int best = 0;
        for (int i = 1; i < k; ++i) {
            if (l[i] > mx) {
                mx = l[i];
                best = i;
            }
        }
        float sum = 0.0f;
        for (int i = 0; i < k; ++i) {
            e[i] = expf(l[i] - mx);
            sum += e[i];
        }
        const float log2_sum = log2f(sum);

        uint8_t * rec = out.data() + t * 25;
        for (int i = 0; i < k; ++i) {
            float v = -128.0f;
            if (e[i] > 0.0f) {
                v = ((l[i] - mx) * LOG2E - log2_sum - log2_bg[i]) * BIT_FACTOR;
                v = v < 0.0f ? v - 0.5f : v + 0.5f;
            }
            if (v < -128.0f) v = -128.0f;
            if (v >  127.0f) v =  127.0f;
            rec[i] = (uint8_t) (int8_t) (int) v;
        }
        for (int i = k; i < 20; ++i) {
            rec[i] = (uint8_t) (int8_t) (-128);
        }
        rec[20] = (uint8_t) best;
        rec[21] = (uint8_t) best;
        rec[22] = 1;
        rec[23] = 0;
        rec[24] = 0;
    }
}

}

bool ModernProst::predict_profiles_many(const std::vector<std::string> & seqs,
                                        std::vector<std::vector<uint8_t>> & rec_3di,
                                        std::vector<std::vector<uint8_t>> & rec_12st,
                                        const ModernProstBatchPolicy & pol,
                                        const std::function<void(size_t)> & on_done) {
    const size_t N = seqs.size();
    rec_3di.assign(N, {});
    rec_12st.assign(N, {});
    if (N == 0) return true;

    struct Item { size_t owner; int chunk; std::string seq; };
    std::vector<Item> items;
    std::vector<int> nchunks(N, 1);
    for (size_t i = 0; i < N; ++i) {
        const int L = (int) seqs[i].size();
        if (L == 0) continue;
        if (pol.chunk_len > 0 && L > pol.chunk_len) {
            const int n = (L + pol.chunk_len - 1) / pol.chunk_len;
            const int base = L / n, rem = L % n;
            nchunks[i] = n;
            int start = 0;
            for (int c = 0; c < n; ++c) {
                const int size = base + (c < rem ? 1 : 0);
                items.push_back({ i, c, seqs[i].substr(start, size) });
                start += size;
            }
        } else {
            items.push_back({ i, 0, seqs[i] });
        }
    }
    std::sort(items.begin(), items.end(),
              [](const Item & a, const Item & b) { return a.seq.size() > b.seq.size(); });

    std::vector<std::vector<uint8_t>> part3(items.size()), part12(items.size());

    std::vector<std::vector<size_t>> batches;
    {
        std::vector<size_t> cur; long residues = 0;
        for (size_t k = 0; k < items.size(); ++k) {
            cur.push_back(k);
            residues += (long) items[k].seq.size();
            if ((int) cur.size() >= pol.batch_size || residues >= pol.max_residues) {
                batches.push_back(std::move(cur)); cur.clear(); residues = 0;
            }
        }
        if (!cur.empty()) batches.push_back(std::move(cur));
    }

    std::vector<int> left = nchunks;
    if (on_done) {
        size_t empty = 0;
        for (size_t i = 0; i < N; ++i) empty += seqs[i].empty();
        if (empty) on_done(empty);
    }
    auto to_records = [&](const std::vector<size_t> & idx,
                          std::vector<std::vector<float>> & l3, std::vector<std::vector<float>> & l12) {
        size_t finished = 0;
        for (size_t q = 0; q < idx.size(); ++q) {
            const size_t k = idx[q];
            logits_to_record(l3[q].data(),  items[k].seq.size(), 20, BACKPROB_3DI,  part3[k]);
            logits_to_record(l12[q].data(), items[k].seq.size(), 12, BACKPROB_12ST, part12[k]);
            finished += --left[items[k].owner] == 0;
        }
        if (on_done && finished) on_done(finished);
    };
    Staged prev; const std::vector<size_t> * prev_idx = nullptr;
    for (size_t bi = 0; bi < batches.size(); ++bi) {
        std::vector<std::string> seqs_b;
        for (size_t k : batches[bi]) seqs_b.push_back(items[k].seq);
        Staged cur;
        if (!stage(seqs_b, cur, (int) (bi & 1), prev_idx ? prev.c : nullptr)) return false;
        if (!upload(cur)) return false;
        std::vector<std::vector<float>> l3, l12;
        if (prev_idx && !collect(prev, l3, l12)) return false;
        if (!compute_async(cur)) return false;
        if (prev_idx) to_records(*prev_idx, l3, l12);
        prev = std::move(cur); prev_idx = &batches[bi];
    }
    if (prev_idx) {
        std::vector<std::vector<float>> l3, l12;
        if (!collect(prev, l3, l12)) return false;
        to_records(*prev_idx, l3, l12);
    }

    std::vector<std::vector<std::pair<int, size_t>>> byOwner(N);
    for (size_t k = 0; k < items.size(); ++k) byOwner[items[k].owner].push_back({items[k].chunk, k});
    for (size_t i = 0; i < N; ++i) {
        auto & v = byOwner[i];
        std::sort(v.begin(), v.end());
        for (auto & pr : v) {
            rec_3di[i].insert (rec_3di[i].end(),  part3 [pr.second].begin(), part3 [pr.second].end());
            rec_12st[i].insert(rec_12st[i].end(), part12[pr.second].begin(), part12[pr.second].end());
        }
    }
    return true;
}

std::vector<std::string> ModernProstModel::getGpuDevices() {
    std::vector<std::string> devices;
    for (size_t i = 0; i < ggml_backend_dev_count(); ++i) {
        ggml_backend_dev_t dev = ggml_backend_dev_get(i);
        const enum ggml_backend_dev_type type = ggml_backend_dev_type(dev);
        if (type == GGML_BACKEND_DEVICE_TYPE_GPU || type == GGML_BACKEND_DEVICE_TYPE_IGPU) {
            std::string name = ggml_backend_dev_name(dev);
            std::string desc = ggml_backend_dev_description(dev);
            // ignore Metal in CI
            if (isMetalDevice(name) && desc.find("Paravirtual") != std::string::npos) {
                continue;
            }
            devices.push_back(name);
        }
    }
    return devices;
}
