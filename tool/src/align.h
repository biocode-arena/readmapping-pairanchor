// Banded affine-gap dynamic programming with optional clipping and traceback.
#pragma once
#include <climits>

#include "util.h"

struct Scoring {
    int ma = 1;    // match
    int mm = 4;    // mismatch penalty
    int go = 6;    // gap open (a gap of length l costs go + l*ge)
    int ge = 1;    // gap extend
    int clip = 5;  // penalty for clipping a read end
    int nmm = 1;   // penalty for a position with an N
};

// CIGAR operations packed as len << 4 | op, with BAM op codes.
enum { OP_M = 0, OP_I = 1, OP_D = 2, OP_S = 4 };

static inline void cigar_push(std::vector<uint32_t>& c, int op, uint32_t len) {
    if (len == 0) return;
    if (!c.empty() && (c.back() & 0xf) == (uint32_t)op)
        c.back() += len << 4;
    else
        c.push_back(len << 4 | op);
}

static inline void cigar_append(std::vector<uint32_t>& c, const std::vector<uint32_t>& d) {
    for (uint32_t x : d) cigar_push(c, x & 0xf, x >> 4);
}

static inline void cigar_str(const std::vector<uint32_t>& c, OutBuf& o) {
    static const char ops[] = "MIDNSHP=X";
    for (uint32_t x : c) {
        o.put_int(x >> 4);
        o.putc(ops[x & 0xf]);
    }
}

static inline int cigar_ref_len(const std::vector<uint32_t>& c) {
    int n = 0;
    for (uint32_t x : c) {
        int op = x & 0xf;
        if (op == OP_M || op == OP_D) n += x >> 4;
    }
    return n;
}

static inline int cigar_query_len(const std::vector<uint32_t>& c) {
    int n = 0;
    for (uint32_t x : c) {
        int op = x & 0xf;
        if (op == OP_M || op == OP_I || op == OP_S) n += x >> 4;
    }
    return n;
}

extern int g_force_scalar;

enum { DP_RSTART_FREE = 1, DP_QSTART_CLIP = 2, DP_REND_FREE = 4, DP_QEND_CLIP = 8 };

struct DPOut {
    int score;
    int qb, qe;  // aligned query interval
    int tb, te;  // aligned target interval
};

struct DPBuf {
    std::vector<int> H0, H1, F0, F1;
    std::vector<uint8_t> tb;
    std::vector<uint8_t> tpad;
};

static inline int sub_score(uint8_t a, uint8_t b, const Scoring& sc) {
    if (a > 3 || b > 3) return -sc.nmm;
    return a == b ? sc.ma : -sc.mm;
}

// Per-query-position match score / mismatch penalty (quality aware); null = constant.
struct QScore {
    const int8_t* ma = nullptr;
    const int8_t* mm = nullptr;
};

static void dp_traceback(const uint8_t* T, int stride, int L, int dlo, int flags, int best_i, int best_j, DPOut* out,
                         std::vector<uint32_t>* cigar);

// Banded alignment of q[0..L) against t[0..M). Cell (i, j) has q[0..i) and
// t[0..j) consumed; the band is dlo <= j - i <= dhi. Flags choose free target
// start/end and query clipping (penalty sc.clip). Returns the score, or INT_MIN/2
// when no alignment fits the band. With cigar non-null, fills it (S for clips).
static int band_dp_scalar(const uint8_t* q, int L, const uint8_t* t, int M, int dlo, int dhi, const Scoring& sc,
                          int flags, DPBuf& buf, DPOut* out, std::vector<uint32_t>* cigar, QScore qs = QScore()) {
    const int NEG = INT_MIN / 4;
    if (dlo > dhi) std::swap(dlo, dhi);
    const int BW = dhi - dlo + 1;
    buf.H0.resize(BW + 1);
    buf.H1.resize(BW + 1);
    buf.F0.resize(BW + 1);
    buf.F1.resize(BW + 1);
    int* Hp = buf.H0.data();
    int* Hc = buf.H1.data();
    int* Fp = buf.F0.data();
    int* Fc = buf.F1.data();
    const bool tb = cigar != nullptr;
    if (tb) buf.tb.resize((size_t)(L + 1) * BW);
    uint8_t* T = tb ? buf.tb.data() : nullptr;
    const int goe = sc.go + sc.ge, ge = sc.ge;
    for (int b = 0; b < BW; b++) {
        int j = dlo + b;
        if (j < 0 || j > M)
            Hp[b] = NEG;
        else if (flags & DP_RSTART_FREE)
            Hp[b] = 0;
        else
            Hp[b] = j == 0 ? 0 : -(sc.go + j * ge);
        Fp[b] = NEG;
    }
    Hp[BW] = NEG;
    Fp[BW] = NEG;
    Hc[BW] = NEG;
    Fc[BW] = NEG;
    int best = NEG, best_i = -1, best_j = -1;
    const bool qclip_s = flags & DP_QSTART_CLIP, qclip_e = flags & DP_QEND_CLIP;
    for (int i = 1; i <= L; i++) {
        const uint8_t qi = q[i - 1];
        const int sma = qs.ma ? qs.ma[i - 1] : sc.ma, smm = qs.mm ? qs.mm[i - 1] : sc.mm;
        int e = NEG, hl = NEG;
        int rb = NEG, rbj = -1;
        uint8_t* Tr = tb ? T + (size_t)i * BW : nullptr;
        int b0 = std::max(0, -(i + dlo));
        int b1 = std::min(BW - 1, M - (i + dlo));
        for (int b = 0; b < b0 && b < BW; b++) {
            Hc[b] = NEG;
            Fc[b] = NEG;
        }
        for (int b = b0; b <= b1; b++) {
            const int j = i + dlo + b;
            int fo = Hp[b + 1] - goe, fe = Fp[b + 1] - ge;
            int f = fo >= fe ? fo : fe;
            int eo = hl - goe, ee = e - ge;
            int en = eo >= ee ? eo : ee;
            int h = NEG;
            int src = 3;
            if (j >= 1) {
                const uint8_t tj = t[j - 1];
                h = Hp[b] + ((qi > 3 || tj > 3) ? -sc.nmm : (qi == tj ? sma : -smm));
                src = 0;
            }
            if (en > h) {
                h = en;
                src = 1;
            }
            if (f > h) {
                h = f;
                src = 2;
            }
            if (qclip_s && -sc.clip > h) {
                h = -sc.clip;
                src = 3;
            }
            Hc[b] = h;
            Fc[b] = f;
            e = en;
            hl = h;
            if (tb) Tr[b] = (uint8_t)(src | ((ee > eo) << 2) | ((fe > fo) << 3));
            if (h > rb) {
                rb = h;
                rbj = j;
            }
        }
        for (int b = std::max(b1 + 1, 0); b < BW; b++) {
            Hc[b] = NEG;
            Fc[b] = NEG;
        }
        if (qclip_e && i < L && rbj >= 0 && rb - sc.clip > best) {
            best = rb - sc.clip;
            best_i = i;
            best_j = rbj;
        }
        std::swap(Hp, Hc);
        std::swap(Fp, Fc);
    }
    // Last row (i == L).
    if (flags & DP_REND_FREE) {
        for (int b = 0; b < BW; b++) {
            int j = L + dlo + b;
            if (j < 0 || j > M) continue;
            if (Hp[b] > best || (Hp[b] == best && best_i != L)) {
                best = Hp[b];
                best_i = L;
                best_j = j;
            }
        }
    } else {
        int b = M - L - dlo;
        if (b >= 0 && b < BW && Hp[b] > NEG / 2 && Hp[b] >= best) {
            best = Hp[b];
            best_i = L;
            best_j = M;
        }
    }
    if (best_i < 0 || best <= NEG / 2) return INT_MIN / 2;
    if (out) {
        out->score = best;
        out->qe = best_i;
        out->te = best_j;
        out->qb = 0;
        out->tb = 0;
    }
    if (!tb) return best;
    dp_traceback(T, BW, L, dlo, flags, best_i, best_j, out, cigar);
    return best;
}

// Traceback over direction bytes T (row stride `stride`): bits 0-1 source of H
// (0 diagonal, 1 E, 2 F, 3 clipped start), bit 2 E extended, bit 3 F extended.
static void dp_traceback(const uint8_t* T, int stride, int L, int dlo, int flags, int best_i, int best_j, DPOut* out,
                         std::vector<uint32_t>* cigar) {
    const int BW = stride;
    std::vector<uint32_t> rc;  // reversed ops
    int i = best_i, j = best_j, state = 0;
    if (i < L) rc.push_back((uint32_t)(L - i) << 4 | OP_S);
    auto push = [&](int op) {
        if (!rc.empty() && (int)(rc.back() & 0xf) == op)
            rc.back() += 1 << 4;
        else
            rc.push_back(1u << 4 | op);
    };
    while (i > 0) {
        int b = j - i - dlo;
        uint8_t v = T[(size_t)i * BW + b];
        if (state == 0) {
            int src = v & 3;
            if (src == 0) {
                push(OP_M);
                i--;
                j--;
                continue;
            } else if (src == 1) {
                state = 1;
            } else if (src == 2) {
                state = 2;
            } else {
                rc.push_back((uint32_t)i << 4 | OP_S);
                break;
            }
        }
        if (state == 1) {
            push(OP_D);
            if (!((v >> 2) & 1)) state = 0;
            j--;
        } else {
            push(OP_I);
            if (!((v >> 3) & 1)) state = 0;
            i--;
        }
    }
    int qb = (i > 0) ? i : 0;
    if (i <= 0 && j > 0 && !(flags & DP_RSTART_FREE)) {
        // global start: leading deletion along row 0
        rc.push_back((uint32_t)j << 4 | OP_D);
        j = 0;
    }
    if (out) {
        out->qb = qb;
        out->tb = j;
    }
    cigar->clear();
    for (int x = (int)rc.size() - 1; x >= 0; x--) cigar_push(*cigar, rc[x] & 0xf, rc[x] >> 4);
}

#include "simd_dp.h"

// Dispatch: AVX2 version for bands up to 64 wide and short queries.
static inline int band_dp(const uint8_t* q, int L, const uint8_t* t, int M, int dlo, int dhi, const Scoring& sc,
                          int flags, DPBuf& buf, DPOut* out, std::vector<uint32_t>* cigar, QScore qs = QScore()) {
#ifdef __AVX2__
    if (dlo > dhi) std::swap(dlo, dhi);
    if (dhi - dlo + 1 <= 64 && L <= 2000 && M <= 20000 && dlo > -10000 && dhi < 10000 && !g_force_scalar)
        return band_dp_simd(q, L, t, M, dlo, dhi, sc, flags, buf, out, cigar, qs);
#endif
    return band_dp_scalar(q, L, t, M, dlo, dhi, sc, flags, buf, out, cigar, qs);
}
