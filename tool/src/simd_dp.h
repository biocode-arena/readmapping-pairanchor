// AVX2 banded affine-gap DP: one band row is NV vectors of 16 int16 lanes.
// Diagonal and vertical (F) terms use only the previous row; the horizontal
// gap (E) is a max-plus prefix scan in log steps. Same semantics, scores and
// traceback encoding as band_dp_scalar.
#pragma once
#ifdef __AVX2__
#include <immintrin.h>

// lane b <- lane b-K, lanes below K from the top of prev
template <int K>
static inline __m256i sh_up(__m256i cur, __m256i prev) {
    __m256i t = _mm256_permute2x128_si256(cur, prev, 0x03);  // [prev.high | cur.low]
    if constexpr (K == 8)
        return t;
    else
        return _mm256_alignr_epi8(cur, t, 16 - 2 * K);
}

// lane b <- lane b+1, top lane from lane 0 of next
static inline __m256i sh_down1(__m256i cur, __m256i next) {
    __m256i t = _mm256_permute2x128_si256(cur, next, 0x21);  // [cur.high | next.low]
    return _mm256_alignr_epi8(t, cur, 2);
}

static int band_dp_simd(const uint8_t* q, int L, const uint8_t* t, int M, int dlo, int dhi, const Scoring& sc,
                        int flags, DPBuf& buf, DPOut* out, std::vector<uint32_t>* cigar, QScore qs) {
    const int BW = dhi - dlo + 1;
    const int NV = (BW + 15) / 16;
    const int stride = 16 * NV;
    const int16_t NEG = -30000;
    // Padded target: code 5 outside [0, M). Row i reads T0[i + dlo - 1 + b].
    const int lo_idx = dlo;
    const int hi_idx = L + dlo - 1 + stride;
    const int PADL = std::max(0, -lo_idx) + 16;
    const size_t tlen = (size_t)PADL + std::max(hi_idx, M) + 32;
    if (buf.tpad.size() < tlen) buf.tpad.resize(tlen);
    uint8_t* tp = buf.tpad.data();
    memset(tp, 5, PADL);
    memcpy(tp + PADL, t, M);
    memset(tp + PADL + M, 5, tlen - PADL - M);
    const uint8_t* T0 = tp + PADL;
    const bool tb = cigar != nullptr;
    if (tb && buf.tb.size() < (size_t)(L + 1) * stride) buf.tb.resize((size_t)(L + 1) * stride);
    uint8_t* TB = tb ? buf.tb.data() : nullptr;

    const __m256i vneg = _mm256_set1_epi16(NEG);
    const __m256i vgoe = _mm256_set1_epi16((int16_t)(sc.go + sc.ge));
    const __m256i vge = _mm256_set1_epi16((int16_t)sc.ge);
    const __m256i vnmm = _mm256_set1_epi16((int16_t)-sc.nmm);
    const __m256i v4 = _mm256_set1_epi16(4), v5 = _mm256_set1_epi16(5);
    const __m256i vclip = _mm256_set1_epi16((int16_t)sc.clip);
    const __m256i vstart = _mm256_set1_epi16((int16_t)-sc.clip);
    const __m256i lane = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    const __m256i vM1 = _mm256_set1_epi16((int16_t)(M + 1));
    const __m256i vm1 = _mm256_set1_epi16(-1);
    const __m256i c1 = _mm256_set1_epi16(1), c2 = _mm256_set1_epi16(2), c3 = _mm256_set1_epi16(3);
    const __m256i c4 = _mm256_set1_epi16(4), c8 = _mm256_set1_epi16(8);
    const __m256i g1 = _mm256_set1_epi16((int16_t)sc.ge), g2 = _mm256_set1_epi16((int16_t)(2 * sc.ge));
    const __m256i g4 = _mm256_set1_epi16((int16_t)(4 * sc.ge)), g8 = _mm256_set1_epi16((int16_t)(8 * sc.ge));
    const __m256i g16 = _mm256_set1_epi16((int16_t)(16 * sc.ge)), g32 = _mm256_set1_epi16((int16_t)(32 * sc.ge));
    const bool qclip_s = flags & DP_QSTART_CLIP, qclip_e = flags & DP_QEND_CLIP;

    __m256i Hp[4], Fp[4], Hc[4], Fc[4], E[4], E0[4], Hpre[4], D[4], fext[4], loff[4], bval[4];
    __m256i bestv[4], bestr[4];
    for (int v = 0; v < NV; v++) {
        loff[v] = _mm256_add_epi16(lane, _mm256_set1_epi16((int16_t)(16 * v)));
        bval[v] = _mm256_cmpgt_epi16(_mm256_set1_epi16((int16_t)BW), loff[v]);
        __m256i jv = _mm256_add_epi16(loff[v], _mm256_set1_epi16((int16_t)dlo));
        __m256i valid = _mm256_and_si256(_mm256_and_si256(_mm256_cmpgt_epi16(jv, vm1), _mm256_cmpgt_epi16(vM1, jv)), bval[v]);
        __m256i h0;
        if (flags & DP_RSTART_FREE) {
            h0 = _mm256_setzero_si256();
        } else {
            __m256i pen = _mm256_adds_epi16(_mm256_set1_epi16((int16_t)sc.go), _mm256_mullo_epi16(jv, vge));
            h0 = _mm256_subs_epi16(_mm256_setzero_si256(), pen);
            h0 = _mm256_blendv_epi8(h0, _mm256_setzero_si256(), _mm256_cmpeq_epi16(jv, _mm256_setzero_si256()));
        }
        Hp[v] = _mm256_blendv_epi8(vneg, h0, valid);
        Fp[v] = vneg;
        bestv[v] = vneg;
        bestr[v] = _mm256_setzero_si256();
    }
    for (int i = 1; i <= L; i++) {
        const int qi = q[i - 1];
        const int16_t sma = (int16_t)(qs.ma ? qs.ma[i - 1] : sc.ma), smm = (int16_t)(qs.mm ? qs.mm[i - 1] : sc.mm);
        const __m256i vma = _mm256_set1_epi16(sma), vmm = _mm256_set1_epi16((int16_t)-smm);
        const __m256i vq = _mm256_set1_epi16((int16_t)qi);
        const uint8_t* trow = T0 + (i + dlo - 1);
        const __m256i vbase = _mm256_set1_epi16((int16_t)(i + dlo));
        for (int v = 0; v < NV; v++) {
            __m256i tv = _mm256_cvtepu8_epi16(_mm_loadu_si128((const __m128i*)(trow + 16 * v)));
            __m256i s = qi > 3 ? vnmm : _mm256_blendv_epi8(vmm, vma, _mm256_cmpeq_epi16(tv, vq));
            s = _mm256_blendv_epi8(s, vnmm, _mm256_cmpeq_epi16(tv, v4));
            s = _mm256_blendv_epi8(s, vneg, _mm256_cmpeq_epi16(tv, v5));
            D[v] = _mm256_adds_epi16(Hp[v], s);
            __m256i hn = sh_down1(Hp[v], v + 1 < NV ? Hp[v + 1] : vneg);
            __m256i fn = sh_down1(Fp[v], v + 1 < NV ? Fp[v + 1] : vneg);
            __m256i fo = _mm256_subs_epi16(hn, vgoe), fe = _mm256_subs_epi16(fn, vge);
            Fc[v] = _mm256_max_epi16(fo, fe);
            fext[v] = _mm256_cmpgt_epi16(fe, fo);
            __m256i hp = _mm256_max_epi16(D[v], Fc[v]);
            if (qclip_s) hp = _mm256_max_epi16(hp, vstart);
            Hpre[v] = hp;
        }
        for (int v = 0; v < NV; v++) {
            E0[v] = _mm256_subs_epi16(sh_up<1>(Hpre[v], v > 0 ? Hpre[v - 1] : vneg), vgoe);
            E[v] = E0[v];
        }
        for (int v = NV - 1; v >= 0; v--)
            E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(sh_up<1>(E[v], v > 0 ? E[v - 1] : vneg), g1));
        for (int v = NV - 1; v >= 0; v--)
            E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(sh_up<2>(E[v], v > 0 ? E[v - 1] : vneg), g2));
        for (int v = NV - 1; v >= 0; v--)
            E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(sh_up<4>(E[v], v > 0 ? E[v - 1] : vneg), g4));
        for (int v = NV - 1; v >= 0; v--)
            E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(sh_up<8>(E[v], v > 0 ? E[v - 1] : vneg), g8));
        if (NV > 1)
            for (int v = NV - 1; v >= 1; v--) E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(E[v - 1], g16));
        if (NV > 2)
            for (int v = NV - 1; v >= 2; v--) E[v] = _mm256_max_epi16(E[v], _mm256_subs_epi16(E[v - 2], g32));
        uint8_t* tbrow = tb ? TB + (size_t)i * stride : nullptr;
        for (int v = 0; v < NV; v++) {
            __m256i jv = _mm256_add_epi16(vbase, loff[v]);
            __m256i valid =
                _mm256_and_si256(_mm256_and_si256(_mm256_cmpgt_epi16(jv, vm1), _mm256_cmpgt_epi16(vM1, jv)), bval[v]);
            __m256i h = _mm256_max_epi16(Hpre[v], E[v]);
            Hc[v] = _mm256_blendv_epi8(vneg, h, valid);
            Fc[v] = _mm256_blendv_epi8(vneg, Fc[v], valid);
            if (tb) {
                __m256i es = sh_up<1>(E[v], v > 0 ? E[v - 1] : vneg);
                __m256i eext = _mm256_cmpgt_epi16(_mm256_subs_epi16(es, vge), E0[v]);
                __m256i srcE = _mm256_cmpgt_epi16(E[v], D[v]);
                __m256i m1 = _mm256_max_epi16(D[v], E[v]);
                __m256i srcF = _mm256_cmpgt_epi16(Fc[v], m1);
                __m256i code = _mm256_and_si256(srcE, c1);
                code = _mm256_blendv_epi8(code, c2, srcF);
                if (qclip_s) {
                    __m256i m2 = _mm256_max_epi16(m1, Fc[v]);
                    code = _mm256_blendv_epi8(code, c3, _mm256_cmpgt_epi16(vstart, m2));
                }
                code = _mm256_or_si256(code, _mm256_and_si256(eext, c4));
                code = _mm256_or_si256(code, _mm256_and_si256(fext[v], c8));
                __m256i pk = _mm256_permute4x64_epi64(_mm256_packus_epi16(code, code), 0x08);
                _mm_storeu_si128((__m128i*)(tbrow + 16 * v), _mm256_castsi256_si128(pk));
            }
            if (qclip_e && i < L) {
                __m256i cand = _mm256_subs_epi16(Hc[v], vclip);
                __m256i gt = _mm256_cmpgt_epi16(cand, bestv[v]);
                bestv[v] = _mm256_max_epi16(bestv[v], cand);
                bestr[v] = _mm256_blendv_epi8(bestr[v], _mm256_set1_epi16((int16_t)i), gt);
            }
        }
        for (int v = 0; v < NV; v++) {
            Hp[v] = Hc[v];
            Fp[v] = Fc[v];
        }
    }
    // Pick the end cell.
    int best = NEG, best_i = -1, best_j = -1;
    alignas(32) int16_t hv[16], hr[16];
    if (qclip_e) {
        for (int v = 0; v < NV; v++) {
            _mm256_store_si256((__m256i*)hv, bestv[v]);
            _mm256_store_si256((__m256i*)hr, bestr[v]);
            for (int x = 0; x < 16; x++) {
                int b = 16 * v + x;
                if (b >= BW || hv[x] <= NEG / 2 + 1000) continue;
                int r = hr[x];
                if (hv[x] > best || (hv[x] == best && (r < best_i || (r == best_i && b + r + dlo < best_j)))) {
                    best = hv[x];
                    best_i = r;
                    best_j = r + dlo + b;
                }
            }
        }
    }
    for (int v = 0; v < NV; v++) {
        _mm256_store_si256((__m256i*)hv, Hp[v]);
        for (int x = 0; x < 16; x++) {
            int b = 16 * v + x;
            if (b >= BW) continue;
            int j = L + dlo + b;
            if (j < 0 || j > M || hv[x] <= NEG / 2 + 1000) continue;
            if (flags & DP_REND_FREE) {
                if (hv[x] > best || (hv[x] == best && best_i != L)) {
                    best = hv[x];
                    best_i = L;
                    best_j = j;
                }
            } else if (j == M && hv[x] >= best) {
                best = hv[x];
                best_i = L;
                best_j = M;
            }
        }
    }
    if (best_i < 0 || best <= NEG / 2 + 1000) return INT_MIN / 2;
    if (out) {
        out->score = best;
        out->qe = best_i;
        out->te = best_j;
        out->qb = 0;
        out->tb = 0;
    }
    if (tb) dp_traceback(TB, stride, L, dlo, flags, best_i, best_j, out, cigar);
    return best;
}
#endif

#ifdef __AVX2__
// Score-only banded DP of one query against up to 16 target windows at once
// (one int16 lane per target). Every window uses the same band dlo..dhi
// relative to its own start; window l has length M[l] (cells with j > M[l]
// are invalid; bases outside the real sequence must be code 5 in tw).
// Flags: free target start/end, query clipping at both ends. Returns per lane
// the best score (INT_MIN/2 if none) and the end column te.
struct BatchBuf {
    std::vector<uint8_t> tt;   // transposed targets: [pos][16]
    std::vector<uint8_t> raw;  // storage for H and F rows (32-byte aligned inside)
};

static void band_dp_batch16(const uint8_t* q, int L, QScore qs, const uint8_t* const* tw, const int* lead, const int* M,
                            int n, int dlo, int dhi, const Scoring& sc, int* score, int* te, BatchBuf& bb) {
    const int BW = dhi - dlo + 1;
    const int16_t NEG = -30000;
    // positions accessed: j-1 for j in [dlo+1-1, L+dhi] -> [dlo-1, L+dhi-1]
    const int p0 = dlo - 1, p1 = L + dhi;
    const int NP = p1 - p0 + 1;
    bb.tt.assign((size_t)NP * 16, 5);
    int maxM = 0;
    for (int l = 0; l < n; l++) {
        maxM = std::max(maxM, M[l]);
        // window positions below lead[l] lie outside the contig: keep code 5
        const int lo = std::max(std::max(0, p0), lead ? lead[l] : 0), hi = std::min(M[l] - 1, p1);
        const int ld = lead ? lead[l] : 0;
        for (int p = lo; p <= hi; p++) bb.tt[(size_t)(p - p0) * 16 + l] = tw[l][p - ld];
    }
    alignas(32) int16_t mv[16];
    for (int l = 0; l < 16; l++) mv[l] = (int16_t)(l < n ? M[l] + 1 : -1);
    const __m256i vM1 = _mm256_load_si256((const __m256i*)mv);
    const __m256i vneg = _mm256_set1_epi16(NEG);
    const __m256i vgoe = _mm256_set1_epi16((int16_t)(sc.go + sc.ge)), vge = _mm256_set1_epi16((int16_t)sc.ge);
    const __m256i vnmm = _mm256_set1_epi16((int16_t)-sc.nmm);
    const __m256i v4 = _mm256_set1_epi16(4), v5 = _mm256_set1_epi16(5);
    const __m256i vstart = _mm256_set1_epi16((int16_t)-sc.clip), vclip = _mm256_set1_epi16((int16_t)sc.clip);
    bb.raw.resize((size_t)(2 * (BW + 1)) * 32 + 32);
    __m256i* H = (__m256i*)(((uintptr_t)bb.raw.data() + 31) & ~(uintptr_t)31);
    __m256i* F = H + (BW + 1);
    for (int b = 0; b < BW; b++) {
        int j = dlo + b;
        __m256i valid = _mm256_cmpgt_epi16(vM1, _mm256_set1_epi16((int16_t)j));
        H[b] = (j < 0) ? vneg : _mm256_blendv_epi8(vneg, _mm256_setzero_si256(), valid);
        F[b] = vneg;
    }
    H[BW] = vneg;
    F[BW] = vneg;
    __m256i bestv = vneg, bestj = _mm256_setzero_si256();
    for (int i = 1; i <= L; i++) {
        const int qi = q[i - 1];
        const int16_t sma = (int16_t)(qs.ma ? qs.ma[i - 1] : sc.ma), smm = (int16_t)(qs.mm ? qs.mm[i - 1] : sc.mm);
        const __m256i vma = _mm256_set1_epi16(sma), vmm = _mm256_set1_epi16((int16_t)-smm);
        const __m256i vq = _mm256_set1_epi16((int16_t)qi);
        __m256i e = vneg, hl = vneg;
        const bool last = i == L;
        for (int b = 0; b < BW; b++) {
            const int j = i + dlo + b;
            __m256i h;
            if (j < 0) {
                H[b] = vneg;
                F[b] = vneg;
                e = vneg;
                hl = vneg;
                continue;
            }
            __m256i tv = _mm256_cvtepu8_epi16(_mm_load_si128((const __m128i*)(bb.tt.data() + (size_t)(j - 1 - p0) * 16)));
            __m256i s = qi > 3 ? vnmm : _mm256_blendv_epi8(vmm, vma, _mm256_cmpeq_epi16(tv, vq));
            s = _mm256_blendv_epi8(s, vnmm, _mm256_cmpeq_epi16(tv, v4));
            s = _mm256_blendv_epi8(s, vneg, _mm256_cmpeq_epi16(tv, v5));
            __m256i d = _mm256_adds_epi16(H[b], s);
            __m256i f = _mm256_max_epi16(_mm256_subs_epi16(H[b + 1], vgoe), _mm256_subs_epi16(F[b + 1], vge));
            e = _mm256_max_epi16(_mm256_subs_epi16(hl, vgoe), _mm256_subs_epi16(e, vge));
            h = _mm256_max_epi16(_mm256_max_epi16(d, f), _mm256_max_epi16(e, vstart));
            __m256i valid = _mm256_cmpgt_epi16(vM1, _mm256_set1_epi16((int16_t)j));
            h = _mm256_blendv_epi8(vneg, h, valid);
            f = _mm256_blendv_epi8(vneg, f, valid);
            H[b] = h;
            F[b] = f;
            hl = h;
            if (!last) {
                __m256i c = _mm256_subs_epi16(h, vclip);
                __m256i gt = _mm256_cmpgt_epi16(c, bestv);
                bestv = _mm256_max_epi16(bestv, c);
                bestj = _mm256_blendv_epi8(bestj, _mm256_set1_epi16((int16_t)j), gt);
            } else {
                __m256i ge_ = _mm256_or_si256(_mm256_cmpgt_epi16(h, bestv), _mm256_cmpeq_epi16(h, bestv));
                bestv = _mm256_max_epi16(bestv, h);
                bestj = _mm256_blendv_epi8(bestj, _mm256_set1_epi16((int16_t)j), ge_);
            }
        }
    }
    alignas(32) int16_t sv[16], jv[16];
    _mm256_store_si256((__m256i*)sv, bestv);
    _mm256_store_si256((__m256i*)jv, bestj);
    for (int l = 0; l < n; l++) {
        score[l] = sv[l] <= NEG / 2 + 1000 ? INT_MIN / 2 : sv[l];
        te[l] = jv[l];
    }
}
#endif
