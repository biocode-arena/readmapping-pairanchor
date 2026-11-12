// Minimizer sketching and a bucketed hash index of reference minimizers.
#pragma once
#include "ref.h"

struct Minimizer {
    uint64_t h;      // hash of the canonical k-mer
    uint32_t pos;    // start of the k-mer
    uint32_t strand; // 0: forward k-mer is canonical, 1: reverse complement is
};

// (w,k)-minimizers of s[0..len). Windows hold w consecutive k-mers; N resets.
// Ties keep the leftmost k-mer. Positions are offset by base.
static void sketch(const uint8_t* s, uint32_t len, int k, int w, uint32_t base,
                   std::vector<Minimizer>& out) {
    const uint64_t mask = k >= 32 ? ~0ULL : ((1ULL << (2 * k)) - 1);
    const int shift = 2 * (k - 1);
    struct Slot {
        uint64_t h;
        uint32_t pos;
        uint32_t strand;
        int64_t idx;
    };
    Slot buf[256];
    uint64_t fwd = 0, rev = 0;
    int l = 0;
    int64_t nk = 0;  // k-mers since the last reset
    uint64_t min_h = ~0ULL;
    int64_t min_idx = -1;
    int min_slot = -1;
    int64_t last_emit = -1;
    for (uint32_t i = 0; i < len; i++) {
        uint8_t c = s[i];
        if (c > 3) {
            l = 0;
            nk = 0;
            min_h = ~0ULL;
            min_idx = -1;
            min_slot = -1;
            last_emit = -1;
            continue;
        }
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((uint64_t)(3 - c) << shift);
        if (++l < k) continue;
        uint64_t h;
        uint32_t st;
        if (fwd < rev) {
            h = mix64(fwd);
            st = 0;
        } else if (rev < fwd) {
            h = mix64(rev);
            st = 1;
        } else {
            h = ~0ULL;
            st = 0;
        }
        int slot = (int)(nk % w);
        buf[slot] = {h, i + 1 - k, st, nk};
        nk++;
        if (min_idx >= 0 && min_idx <= nk - 1 - w) {
            // the minimum fell out of the window: rescan
            min_h = ~0ULL;
            min_idx = -1;
            int cnt = (int)std::min<int64_t>(nk, w);
            for (int t = 0; t < cnt; t++) {
                const Slot& sl = buf[t];
                if (sl.h < min_h || (sl.h == min_h && sl.idx < min_idx)) {
                    min_h = sl.h;
                    min_idx = sl.idx;
                    min_slot = t;
                }
            }
        } else if (h < min_h) {
            min_h = h;
            min_idx = nk - 1;
            min_slot = slot;
        }
        if (nk >= w && min_h != ~0ULL && min_idx != last_emit) {
            const Slot& sl = buf[min_slot];
            out.push_back({sl.h, base + sl.pos, sl.strand});
            last_emit = min_idx;
        }
    }
}

struct MinimizerIndex {
    int k = 0, w = 0, B = 0;
    std::vector<uint32_t> bucket;   // 2^B + 1 offsets into entries
    std::vector<uint64_t> entries;  // (check32 << 32) | (pos << 1 | strand)

    static inline uint32_t check_of(uint64_t h, int B) { return (uint32_t)(h >> (32 - B)); }

    void build(const Reference& ref, int k_, int w_, int nthreads) {
        k = k_;
        w = w_;
        // Chunks of at most CH bases, overlapping so every window is complete in one.
        const uint32_t CH = 1u << 22;
        struct Chunk {
            uint32_t beg, end;
        };
        std::vector<Chunk> chunks;
        for (auto& c : ref.ctgs) {
            for (uint32_t s = 0; s < c.len; s += CH) {
                uint32_t e = std::min<uint64_t>((uint64_t)s + CH + w + k - 2, c.len);
                chunks.push_back({c.off + s, c.off + e});
                if (e == c.len) break;
            }
        }
        std::vector<std::vector<Minimizer>> parts(chunks.size());
        parallel_for((int64_t)chunks.size(), nthreads, [&](int64_t i) {
            auto& ch = chunks[i];
            parts[i].reserve((size_t)((ch.end - ch.beg) * 2.2 / (w + 1)) + 16);
            sketch(ref.seq.data() + ch.beg, ch.end - ch.beg, k, w, ch.beg, parts[i]);
        });
        size_t total = 0;
        for (auto& p : parts) total += p.size();
        B = 8;
        while (B < 30 && ((size_t)1 << B) < total / 2) B++;
        // Scatter into 256 groups by the top 8 hash bits, then sort each group.
        const int G = 256;
        std::vector<std::vector<size_t>> cnt(parts.size(), std::vector<size_t>(G, 0));
        parallel_for((int64_t)parts.size(), nthreads, [&](int64_t i) {
            for (auto& m : parts[i]) cnt[i][m.h >> 56]++;
        });
        std::vector<size_t> gstart(G + 1, 0);
        for (int g = 0; g < G; g++) {
            size_t s = 0;
            for (size_t i = 0; i < parts.size(); i++) s += cnt[i][g];
            gstart[g + 1] = gstart[g] + s;
        }
        struct HP {
            uint64_t h;
            uint32_t p;
        };
        std::vector<HP> all(total);
        {
            // per (part, group) write cursors
            std::vector<std::vector<size_t>> cur(parts.size(), std::vector<size_t>(G));
            std::vector<size_t> g_cur(gstart.begin(), gstart.end() - 1);
            for (size_t i = 0; i < parts.size(); i++)
                for (int g = 0; g < G; g++) {
                    cur[i][g] = g_cur[g];
                    g_cur[g] += cnt[i][g];
                }
            parallel_for((int64_t)parts.size(), nthreads, [&](int64_t i) {
                auto& c = cur[i];
                for (auto& m : parts[i]) all[c[m.h >> 56]++] = {m.h, (m.pos << 1) | m.strand};
                std::vector<Minimizer>().swap(parts[i]);
            });
        }
        parallel_for(G, nthreads, [&](int64_t g) {
            std::sort(all.begin() + gstart[g], all.begin() + gstart[g + 1], [](const HP& a, const HP& b) {
                return a.h < b.h || (a.h == b.h && a.p < b.p);
            });
        });
        // Drop duplicates from chunk overlaps, then fill entries and buckets.
        std::vector<size_t> keep(G + 1, 0);
        parallel_for(G, nthreads, [&](int64_t g) {
            size_t o = gstart[g];
            for (size_t i = gstart[g]; i < gstart[g + 1]; i++) {
                if (i > gstart[g] && all[i].h == all[i - 1].h && all[i].p == all[i - 1].p) continue;
                all[o++] = all[i];
            }
            keep[g + 1] = o - gstart[g];
        });
        std::vector<size_t> ostart(G + 1, 0);
        for (int g = 0; g < G; g++) ostart[g + 1] = ostart[g] + keep[g + 1];
        entries.assign(ostart[G], 0);
        bucket.assign(((size_t)1 << B) + 1, 0);
        parallel_for(G, nthreads, [&](int64_t g) {
            size_t o = ostart[g];
            size_t nb_per_g = (size_t)1 << (B - 8);
            size_t b0 = (size_t)g * nb_per_g;
            size_t b = b0;
            for (size_t i = gstart[g]; i < gstart[g] + keep[g + 1]; i++, o++) {
                uint64_t h = all[i].h;
                size_t hb = h >> (64 - B);
                while (b <= hb) bucket[b++] = (uint32_t)o;
                entries[o] = ((uint64_t)check_of(h, B) << 32) | all[i].p;
            }
            while (b < b0 + nb_per_g) bucket[b++] = (uint32_t)o;
        });
        bucket[(size_t)1 << B] = (uint32_t)entries.size();
    }

    // Occurrences of hash h: [*beg, *beg + n).
    inline const uint64_t* lookup(uint64_t h, uint32_t* n) const {
        size_t b = h >> (64 - B);
        uint32_t chk = check_of(h, B);
        const uint64_t* p = entries.data() + bucket[b];
        const uint64_t* e = entries.data() + bucket[b + 1];
        while (p < e && (uint32_t)(*p >> 32) < chk) p++;
        const uint64_t* s = p;
        while (p < e && (uint32_t)(*p >> 32) == chk) p++;
        *n = (uint32_t)(p - s);
        return s;
    }

    inline void prefetch(uint64_t h) const {
        size_t b = h >> (64 - B);
        __builtin_prefetch(bucket.data() + b);
    }
};
