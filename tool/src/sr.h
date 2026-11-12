// Paired-end short-read mapping.
#pragma once
#include "align.h"
#include "fastq.h"
#include "index.h"

struct SRParams {
    int k = 19, w = 10;
    uint32_t max_occ = 2000;   // skip minimizers with more occurrences...
    uint32_t max_occ_rescue = 20000;  // ...unless the rest cover too little of the read
    size_t hit_budget = 30000;
    int max_cand = 700;        // candidate loci aligned per read
    int cluster_gap = 16;      // max diagonal step inside one cluster
    int band_pad = 8;          // band slack around the seed diagonals
    int dp_margin = 30;        // DP only for candidates within this of the best ungapped score
    double cov_frac = 0.03;    // align clusters with at least this fraction of the best coverage
    int exact_rule = 1;
    int max_dp = 100000;       // DP alignments per read at most
    int dp_margin_ub = 10;     // DP a clipped candidate if its optimistic score is this close to the best
    double null_frac = 0.45;   // "true locus not found" mass at this fraction of the read's max score
    double lambda = 0.5;       // log-likelihood (nats) per score unit (tuned; 1/1.5 is the scale of the scores)
    double unpaired_pen = 10;  // nats for not pairing
    int rescue_k = 11;
    int threads = 8;
};

// Quality-aware scores: match score and mismatch penalty per Phred value, in
// units of 1/1.5 nat, fitted from mismatch rates of confidently mapped reads.
struct QualModel {
    int8_t ma[128], mm[128];
    QualModel() {
        for (int q = 0; q < 128; q++) {
            ma[q] = 2;
            mm[q] = 5;
        }
    }
    void fit(const std::vector<double>& n, const std::vector<double>& m) {
        const double scale = 1.5;
        double tn = 0, tm = 0;
        for (size_t q = 0; q < n.size(); q++) {
            tn += n[q];
            tm += m[q];
        }
        if (tn < 10000) return;
        double r = (tm + 1) / (tn + 2);
        // smoothed rates, then pool adjacent violators so the rate falls with quality
        std::vector<double> p(n.size()), wt(n.size());
        for (size_t q = 0; q < n.size(); q++) {
            p[q] = (m[q] + 20 * r) / (n[q] + 20);
            wt[q] = n[q] + 20;
        }
        std::vector<double> bv, bw;
        std::vector<int> bc;
        for (size_t q = 0; q < p.size(); q++) {
            bv.push_back(p[q]);
            bw.push_back(wt[q]);
            bc.push_back(1);
            while (bv.size() > 1 && bv[bv.size() - 2] < bv.back()) {
                double w2 = bw[bw.size() - 2] + bw.back();
                double v2 = (bv[bv.size() - 2] * bw[bw.size() - 2] + bv.back() * bw.back()) / w2;
                int c2 = bc[bc.size() - 2] + bc.back();
                bv.pop_back();
                bw.pop_back();
                bc.pop_back();
                bv.back() = v2;
                bw.back() = w2;
                bc.back() = c2;
            }
        }
        size_t q = 0;
        for (size_t b = 0; b < bv.size(); b++)
            for (int c = 0; c < bc[b]; c++, q++) p[q] = bv[b];
        for (q = 0; q < 128; q++) {
            double pq = p[std::min(q, p.size() - 1)];
            pq = std::min(0.74, std::max(1e-4, pq));
            double sm = scale * log(4 * (1 - pq));
            double sx = -scale * log(4 * pq / 3);
            ma[q] = (int8_t)std::max(0.0, std::min(3.0, std::round(sm)));
            mm[q] = (int8_t)std::max(0.0, std::min(10.0, std::round(sx)));
        }
    }
};

struct InsertModel {
    double mean = 350, sd = 100;
    bool fr = true;
    int max_ins() const { return (int)(mean + 6 * sd) + 1; }
    double loglik(int isz) const {
        double z = (isz - mean) / sd;
        return -0.5 * z * z;
    }
};

struct Aln {
    int strand = 0;     // 1: read reverse-complemented
    uint32_t rpos = 0;  // global start of the alignment on the reference
    uint32_t rend = 0;  // global end (exclusive)
    int score = 0;
    int ctg = -1;
    int nm = 0;
    std::vector<uint32_t> cigar;  // filled by ensure_cigar unless has_cigar
    bool has_cigar = false;
    bool exact = false;           // full-length ungapped: CIGAR is <L>M at rpos
    int64_t wb = 0, we = 0;       // DP window (global) for the traceback
    int dlo = 0, dhi = 0;         // DP band, relative to wb
};

struct MateInfo {
    std::vector<uint8_t> q[2];  // read codes, forward and reverse complement
    std::vector<int8_t> qma[2], qmm[2];  // per-position scores, same orientations
    std::vector<int> pma[2];             // prefix sums of qma
    int max_score = 0;
    std::vector<Aln> alns;      // sorted by score, deduplicated
    int n_extra = 0;            // strong candidate loci that were not aligned
    int L = 0;
};

struct SRWorker {
    const Reference& ref;
    const MinimizerIndex& idx;
    const SRParams& P;
    const InsertModel& ins;
    const QualModel& qm;
    Scoring sc;
    DPBuf dp;
    std::vector<Minimizer> mins;
    std::vector<uint64_t> hits;
    struct Cluster {
        int strand;
        int64_t dmin, dmax, dmain;
        int cov;
    };
    std::vector<Cluster> clusters;
    std::vector<int> qposbuf;
    std::vector<int> border;
    std::vector<int> sd[2], lb, rb;
    std::vector<uint32_t> bpos;
    struct MHit {
        const uint64_t* occ;
        uint32_t n;
        uint32_t mi;
    };
    std::vector<MHit> mh;

    SRWorker(const Reference& r, const MinimizerIndex& i, const SRParams& p, const InsertModel& m,
             const QualModel& qmod)
        : ref(r), idx(i), P(p), ins(m), qm(qmod) {
        sc.ma = 2;
        sc.mm = 5;
        sc.go = 10;
        sc.ge = 2;
        sc.clip = 8;
        sc.nmm = 1;
    }
    QScore qscore(const MateInfo& mi, int strand) const { return QScore{mi.qma[strand].data(), mi.qmm[strand].data()}; }

    void encode(const Read& rd, MateInfo& mi) {
        int L = (int)rd.seq.size();
        mi.L = L;
        for (int s = 0; s < 2; s++) {
            mi.q[s].assign(L + 64, 4);  // padded for 32-byte loads
            mi.qma[s].resize(L);
            mi.qmm[s].resize(L);
            mi.pma[s].resize(L + 1);
        }
        mi.max_score = 0;
        for (int i = 0; i < L; i++) {
            uint8_t c = g_nt4[(uint8_t)rd.seq[i]];
            mi.q[0][i] = c;
            mi.q[1][L - 1 - i] = c > 3 ? 4 : 3 - c;
            int qv = std::max(0, std::min(127, (int)(uint8_t)rd.qual[i] - 33));
            mi.qma[0][i] = mi.qma[1][L - 1 - i] = qm.ma[qv];
            mi.qmm[0][i] = mi.qmm[1][L - 1 - i] = qm.mm[qv];
            mi.max_score += qm.ma[qv];
        }
        for (int s = 0; s < 2; s++) {
            mi.pma[s][0] = 0;
            for (int i = 0; i < L; i++) mi.pma[s][i + 1] = mi.pma[s][i] + mi.qma[s][i];
        }
        mi.alns.clear();
        mi.n_extra = 0;
    }

    // Seed, cluster and align candidate loci of one read.
    void map_single(MateInfo& mi) {
        const int L = mi.L;
        if (L < P.k) return;
        mins.clear();
        sketch(mi.q[0].data(), L, P.k, P.w, 0, mins);
        hits.clear();
        const int64_t BIAS = 1LL << 20;
        for (auto& m : mins) idx.prefetch(m.h);
        mh.clear();
        int cov_ok = 0, ce_ok = -1;
        for (uint32_t x = 0; x < mins.size(); x++) {
            uint32_t n;
            const uint64_t* occ = idx.lookup(mins[x].h, &n);
            if (n == 0) continue;
            mh.push_back({occ, n, x});
            if (n <= P.max_occ) {
                int s0 = std::max((int)mins[x].pos, ce_ok), e0 = (int)mins[x].pos + P.k;
                if (e0 > s0) cov_ok += e0 - s0;
                ce_ok = std::max(ce_ok, e0);
            }
        }
        // Use minimizers from the rarest up within a hit budget (those with at most
        // 64 occurrences always). Minimizers above max_occ only join when the
        // others cover less than half the read.
        uint32_t occ_lim = cov_ok < L / 2 ? P.max_occ_rescue : P.max_occ;
        uint32_t occ_cap = 0;
        {
            std::vector<uint32_t>& fr = occ_tmp;
            fr.clear();
            for (auto& z : mh)
                if (z.n <= occ_lim) fr.push_back(z.n);
            std::sort(fr.begin(), fr.end());
            size_t tot = 0;
            for (uint32_t n : fr) {
                if (n > 64 && tot + n > P.hit_budget) break;
                tot += n;
                occ_cap = n;
            }
        }
        for (auto& z : mh) {
            const Minimizer& m = mins[z.mi];
            uint32_t n = z.n;
            const uint64_t* occ = z.occ;
            if (n > occ_cap) continue;
            for (uint32_t t = 0; t < n; t++) {
                uint32_t v = (uint32_t)occ[t];
                int64_t rpos = v >> 1;
                int rs = v & 1;
                int strand = rs != (int)m.strand;
                int64_t qp = strand ? (L - (int64_t)m.pos - P.k) : (int64_t)m.pos;
                int64_t diag = rpos - qp;
                hits.push_back(((uint64_t)strand << 63) | ((uint64_t)(diag + BIAS) << 16) | (uint64_t)qp);
            }
        }
        if (hits.empty()) return;
        if (hits.size() < 512)
            std::sort(hits.begin(), hits.end());
        else
            radix_sort(hits, tmp_hits);
        clusters.clear();
        size_t i = 0;
        while (i < hits.size()) {
            size_t j = i + 1;
            int strand = (int)(hits[i] >> 63);
            int64_t dprev = (int64_t)((hits[i] >> 16) & ((1ULL << 47) - 1)) - BIAS;
            while (j < hits.size()) {
                int s2 = (int)(hits[j] >> 63);
                int64_t d2 = (int64_t)((hits[j] >> 16) & ((1ULL << 47) - 1)) - BIAS;
                if (s2 != strand || d2 - dprev > P.cluster_gap) break;
                dprev = d2;
                j++;
            }
            // coverage of the read by the cluster's seeds, and the dominant diagonal
            qposbuf.clear();
            int64_t dmin = (int64_t)((hits[i] >> 16) & ((1ULL << 47) - 1)) - BIAS;
            int64_t dmax = dprev;
            int64_t best_d = dmin;
            int best_cnt = 0, cnt = 0;
            int64_t cur_d = INT64_MIN;
            for (size_t t = i; t < j; t++) {
                int64_t d = (int64_t)((hits[t] >> 16) & ((1ULL << 47) - 1)) - BIAS;
                if (d != cur_d) {
                    cur_d = d;
                    cnt = 0;
                }
                if (++cnt > best_cnt) {
                    best_cnt = cnt;
                    best_d = d;
                }
                qposbuf.push_back((int)(hits[t] & 0xffff));
            }
            std::sort(qposbuf.begin(), qposbuf.end());
            int cov = 0, ce = -1;
            for (int qp : qposbuf) {
                int s = std::max(qp, ce);
                int e = qp + P.k;
                if (e > s) cov += e - s;
                ce = std::max(ce, e);
            }
            clusters.push_back({strand, dmin, dmax, best_d, cov});
            i = j;
        }
        std::sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) { return a.cov > b.cov; });
        int best_cov = clusters[0].cov;
        // Phase 1: clipped ungapped score of each candidate locus.
        cand.clear();
        int best_est = INT_MIN;
        for (size_t c = 0; c < clusters.size(); c++) {
            const Cluster& cl = clusters[c];
            if (cl.cov < best_cov * P.cov_frac && !cand.empty()) break;
            if ((int)cand.size() >= P.max_cand) {
                if (cl.cov >= best_cov) mi.n_extra++;
                continue;
            }
            Cand cd;
            if (!eval_ungapped(mi, cl, cd)) continue;
            best_est = std::max(best_est, cd.a.score);
            cand.push_back(std::move(cd));
        }
        // Phase 2: banded DP where an indel or clipping could matter, best estimates first.
        std::sort(cand.begin(), cand.end(), [](const Cand& x, const Cand& y) { return x.a.score > y.a.score; });
        int n_dp = 0;
        for (auto& cd : cand) cd.need = false;
        for (auto& cd : cand) {
            Aln& a = cd.a;
            // optimistic score after DP: clipped bases could all match behind an indel
            int ub = a.score;
            if (!cd.multi && cd.clipped > 0) ub += cd.clipped * 2 + sc.clip - (sc.go + sc.ge);
            bool need = !a.exact && (cd.multi ? (a.score >= best_est - P.dp_margin || cd.cov * 2 >= best_cov)
                                              : ub >= best_est - P.dp_margin_ub);
            if (need && n_dp < P.max_dp) {
                n_dp++;
#ifdef __AVX2__
                if (!cd.multi && !g_force_scalar) {
                    cd.need = true;  // single diagonal: scored below, 16 at a time
                    continue;
                }
#endif
                DPOut o;
                int sdp = band_dp(mi.q[a.strand].data(), L, ref.seq.data() + a.wb, (int)(a.we - a.wb), a.dlo, a.dhi, sc,
                                  DP_RSTART_FREE | DP_REND_FREE | DP_QSTART_CLIP | DP_QEND_CLIP, dp, &o, nullptr,
                                  qscore(mi, a.strand));
                if (sdp > a.score && o.te > 0) {
                    a.score = sdp;
                    a.rend = (uint32_t)(a.wb + o.te);
                    if (a.rpos >= a.rend) a.rpos = a.rend - 1;
                }
            }
        }
#ifdef __AVX2__
        batch_dp(mi, L);
#endif
        for (auto& cd : cand) mi.alns.push_back(std::move(cd.a));
        finalize_alns(mi);
    }

#ifdef __AVX2__
    // Score single-diagonal candidates marked `need` with the 16-lane DP.
    void batch_dp(const MateInfo& mi, int L) {
        const int pad = P.band_pad;
        for (int strand = 0; strand < 2; strand++) {
            int n = 0;
            Cand* lanes[16];
            const uint8_t* tw[16];
            int lead[16], M[16];
            int64_t wb[16];
            auto flush = [&]() {
                if (!n) return;
                int sc_[16], te_[16];
                band_dp_batch16(mi.q[strand].data(), L, qscore(mi, strand), tw, lead, M, n, 0, 2 * pad, sc, sc_, te_, bbuf);
                for (int l = 0; l < n; l++) {
                    Aln& a = lanes[l]->a;
                    if (sc_[l] > a.score && te_[l] > 0) {
                        a.score = sc_[l];
                        a.rend = (uint32_t)(wb[l] + te_[l]);
                        if (a.rpos >= a.rend) a.rpos = a.rend - 1;
                    }
                }
                n = 0;
            };
            for (auto& cd : cand) {
                if (!cd.need || cd.a.strand != strand) continue;
                const Contig& c = ref.ctgs[cd.a.ctg];
                int64_t cb = c.off, ce = (int64_t)c.off + c.len;
                int64_t w0 = cd.dmain - pad;
                int64_t s0 = std::max(w0, cb);
                int64_t e0 = std::min(ce, cd.dmain + L + pad);
                if (e0 - w0 <= 0) continue;
                lanes[n] = &cd;
                wb[n] = w0;
                lead[n] = (int)(s0 - w0);
                tw[n] = ref.seq.data() + s0;
                M[n] = (int)(e0 - w0);
                if (++n == 16) flush();
            }
            flush();
        }
    }
#endif

    struct Cand {
        Aln a;
        bool multi = false;
        bool need = false;
        int clipped = 0;
        int cov = 0;
        int64_t dmain = 0;
    };
#ifdef __AVX2__
    BatchBuf bbuf;
#endif
    std::vector<Cand> cand;

    // Ungapped score along the dominant diagonal with optimal end clipping.
    bool eval_ungapped(const MateInfo& mi, const Cluster& cl, Cand& cd) {
        const int L = mi.L;
        const int strand = cl.strand;
        int64_t mid = cl.dmain + L / 2;
        if (mid < 0) mid = 0;
        if (mid >= ref.total_len()) mid = ref.total_len() - 1;
        int ci = ref.contig_of((uint32_t)mid);
        const Contig& c = ref.ctgs[ci];
        int64_t cb = c.off, ce = (int64_t)c.off + c.len;
        const uint8_t* q = mi.q[strand].data();
        const int8_t* qa = mi.qma[strand].data();
        const int8_t* qx = mi.qmm[strand].data();
        const uint8_t* R = ref.seq.data();
        int pre = 0, minA = 0, minA_i = 0, best = INT_MIN, ba = 0, bb = 0;
#ifdef __AVX2__
        if (cl.dmain >= cb && cl.dmain + L <= ce && L <= 512) {
            // Fast path: mismatch bitmask by byte compares; the optimum only
            // changes at mismatches, so scan those with prefix sums of match scores.
            const uint8_t* t = R + cl.dmain;
            const int* pm = mi.pma[strand].data();
            const __m256i v4 = _mm256_set1_epi8(4);
            int nmis = 0;
            int cum = 0;
            for (int off = 0; off < L; off += 32) {
                __m256i va = _mm256_loadu_si256((const __m256i*)(q + off));
                __m256i vb = _mm256_loadu_si256((const __m256i*)(t + off));
                __m256i ne = _mm256_xor_si256(_mm256_cmpeq_epi8(va, vb), _mm256_set1_epi8(-1));
                __m256i nn = _mm256_or_si256(_mm256_cmpeq_epi8(va, v4), _mm256_cmpeq_epi8(vb, v4));
                uint32_t mk = (uint32_t)_mm256_movemask_epi8(_mm256_or_si256(ne, nn));
                uint32_t nk = (uint32_t)_mm256_movemask_epi8(nn);
                if (L - off < 32) {
                    uint32_t keep = (1u << (L - off)) - 1;
                    mk &= keep;
                    nk &= keep;
                }
                while (mk) {
                    int bit = __builtin_ctz(mk);
                    mk &= mk - 1;
                    int m = off + bit;
                    int Pm = pm[m] - cum;
                    int v = Pm - minA - sc.clip;
                    if (v > best) {
                        best = v;
                        bb = m;
                        ba = minA_i;
                    }
                    cum += qa[m] + (((nk >> bit) & 1) ? sc.nmm : qx[m]);
                    nmis++;
                    int ca = pm[m + 1] - cum + sc.clip;
                    if (ca < minA) {
                        minA = ca;
                        minA_i = m + 1;
                    }
                }
            }
            int v = pm[L] - cum - minA;
            if (v > best) {
                best = v;
                bb = L;
                ba = minA_i;
            }
            (void)nmis;
        } else
#endif
        for (int b = 1; b <= L; b++) {
            int64_t tp = cl.dmain + b - 1;
            int x = b - 1;
            int sx;
            if (tp < cb || tp >= ce)
                sx = -10;
            else {
                uint8_t tb = R[tp];
                if (q[x] > 3 || tb > 3)
                    sx = -sc.nmm;
                else
                    sx = q[x] == tb ? qa[x] : -qx[x];
            }
            pre += sx;
            int v = pre - minA - (b < L ? sc.clip : 0);
            if (v > best) {
                best = v;
                bb = b;
                ba = minA_i;
            }
            int ca = pre + sc.clip;
            if (ca < minA) {
                minA = ca;
                minA_i = b;
            }
        }
        if (bb <= ba) return false;
        // Two seed diagonals (one indel): best split of the read between them.
        int best2 = INT_MIN;
        if (cl.dmin != cl.dmax) {
            const int64_t dd[2] = {cl.dmin, cl.dmax};
            sd[0].resize(L + 1);
            sd[1].resize(L + 1);
            for (int z = 0; z < 2; z++) {
                for (int x = 0; x < L; x++) {
                    int64_t tp = dd[z] + x;
                    int sx;
                    if (tp < cb || tp >= ce)
                        sx = -10;
                    else {
                        uint8_t tb = R[tp];
                        if (q[x] > 3 || tb > 3)
                            sx = -sc.nmm;
                        else
                            sx = q[x] == tb ? qa[x] : -qx[x];
                    }
                    sd[z][x] = sx;
                }
            }
            int gap = sc.go + sc.ge * (int)(cl.dmax - cl.dmin);
            lb.resize(L + 1);
            rb.resize(L + 1);
            for (int o = 0; o < 2; o++) {
                const std::vector<int>& sl = sd[o];
                const std::vector<int>& sr = sd[1 - o];
                lb[0] = 0;
                for (int x = 1; x <= L; x++) lb[x] = std::max(lb[x - 1] + sl[x - 1], -sc.clip);
                rb[L] = 0;
                for (int x = L - 1; x >= 0; x--) rb[x] = std::max(rb[x + 1] + sr[x], -sc.clip);
                for (int x = 1; x < L; x++) best2 = std::max(best2, lb[x] + rb[x] - gap);
            }
        }
        int mm = 0;
        for (int x = ba; x < bb; x++) {
            int64_t tp = cl.dmain + x;
            if (q[x] != R[tp] || q[x] > 3) mm++;
        }
        Aln& a = cd.a;
        a.strand = strand;
        a.ctg = ci;
        a.score = std::max(best, best2);
        a.rpos = (uint32_t)(cl.dmain + ba);
        a.rend = (uint32_t)(cl.dmain + bb);
        // A full-length ungapped alignment on a single seed diagonal needs no DP: an
        // indel would split the seeds over two diagonals or force end clipping.
        a.exact = (ba == 0 && bb == L && (mm <= 1 || (cl.dmin == cl.dmax && P.exact_rule)));
        a.nm = mm;
        int pad = P.band_pad;
        a.wb = std::max(cb, cl.dmin - pad);
        a.we = std::min(ce, cl.dmax + L + pad);
        a.dlo = (int)(cl.dmin - pad - a.wb);
        a.dhi = (int)(cl.dmax + pad - a.wb);
        cd.multi = cl.dmin != cl.dmax;
        cd.dmain = cl.dmain;
        cd.clipped = L - (bb - ba);
        cd.cov = cl.cov;
        return true;
    }

    // Compute the CIGAR (and exact coordinates) of an alignment chosen for output.
    void ensure_cigar(const MateInfo& mi, Aln& a) {
        if (a.has_cigar) return;
        const int L = mi.L;
        const uint8_t* q = mi.q[a.strand].data();
        a.cigar.clear();
        if (a.exact) {
            cigar_push(a.cigar, OP_M, L);
            a.rend = a.rpos + L;
        } else {
            DPOut o;
            int s = band_dp(q, L, ref.seq.data() + a.wb, (int)(a.we - a.wb), a.dlo, a.dhi, sc,
                            DP_RSTART_FREE | DP_REND_FREE | DP_QSTART_CLIP | DP_QEND_CLIP, dp, &o, &a.cigar,
                            qscore(mi, a.strand));
            if (s > INT_MIN / 4 && o.te > o.tb) {
                a.rpos = (uint32_t)(a.wb + o.tb);
                a.rend = (uint32_t)(a.wb + o.te);
            } else {
                // fall back to the ungapped placement
                a.cigar.clear();
                int64_t st = std::max<int64_t>(a.rpos, a.wb);
                cigar_push(a.cigar, OP_M, L);
                a.rpos = (uint32_t)st;
                a.rend = (uint32_t)(st + L);
            }
        }
        a.nm = count_nm(q, ref.seq.data() + a.rpos, a.cigar);
        a.has_cigar = true;
    }

    // LSD radix sort of 64-bit keys (11-bit digits over the bits in use).
    static void radix_sort(std::vector<uint64_t>& v, std::vector<uint64_t>& tmp) {
        uint64_t all = 0;
        for (uint64_t x : v) all |= x;
        int bits = 64 - __builtin_clzll(all | 1);
        tmp.resize(v.size());
        uint64_t* src = v.data();
        uint64_t* dst = tmp.data();
        const size_t n = v.size();
        for (int sh = 0; sh < bits; sh += 11) {
            uint32_t cnt[2048] = {0};
            for (size_t i = 0; i < n; i++) cnt[(src[i] >> sh) & 2047]++;
            uint32_t sum = 0;
            for (int d = 0; d < 2048; d++) {
                uint32_t c = cnt[d];
                cnt[d] = sum;
                sum += c;
            }
            for (size_t i = 0; i < n; i++) dst[cnt[(src[i] >> sh) & 2047]++] = src[i];
            std::swap(src, dst);
        }
        if (src != v.data()) memcpy(v.data(), src, n * sizeof(uint64_t));
    }
    std::vector<uint64_t> tmp_hits;
    std::vector<uint32_t> occ_tmp;

    // Sort by score, drop alignments that duplicate a better one.
    void finalize_alns(MateInfo& mi) {
        auto& v = mi.alns;
        const int n = (int)v.size();
        ord.resize(n);
        uint32_t maxlen = 0;
        for (int i = 0; i < n; i++) {
            ord[i] = i;
            maxlen = std::max(maxlen, v[i].rend - v[i].rpos);
        }
        std::sort(ord.begin(), ord.end(), [&](int x, int y) {
            const Aln &a = v[x], &b = v[y];
            if (a.score != b.score) return a.score > b.score;
            if (a.strand != b.strand) return a.strand < b.strand;
            return a.rpos < b.rpos;
        });
        // Greedy in score order; kept alignments sit in a position-sorted index so
        // each overlap test only visits neighbours.
        kept.clear();
        keep_order.clear();
        for (int i : ord) {
            const Aln& a = v[i];
            uint64_t klo = ((uint64_t)a.strand << 32) | (a.rpos > maxlen ? a.rpos - maxlen : 0);
            uint64_t khi = ((uint64_t)a.strand << 32) | a.rend;
            auto it = std::lower_bound(kept.begin(), kept.end(), std::make_pair(klo, -1));
            bool dup = false;
            for (; it != kept.end() && it->first < khi; ++it) {
                const Aln& b = v[it->second];
                if (a.ctg != b.ctg) continue;
                uint32_t lo = std::max(a.rpos, b.rpos), hi = std::min(a.rend, b.rend);
                if (hi > lo && (hi - lo) * 2 > std::min(a.rend - a.rpos, b.rend - b.rpos)) {
                    dup = true;
                    break;
                }
            }
            if (dup) continue;
            auto key = std::make_pair(((uint64_t)a.strand << 32) | a.rpos, i);
            kept.insert(std::upper_bound(kept.begin(), kept.end(), key), key);
            keep_order.push_back(i);
        }
        std::vector<Aln> out;
        out.reserve(keep_order.size());
        for (int i : keep_order) out.push_back(std::move(v[i]));
        v.swap(out);
    }
    std::vector<int> ord, keep_order;
    std::vector<std::pair<uint64_t, int>> kept;

    static int count_nm(const uint8_t* q, const uint8_t* t, const std::vector<uint32_t>& cig) {
        int nm = 0, qi = 0, ti = 0;
        for (uint32_t x : cig) {
            int op = x & 0xf, len = x >> 4;
            if (op == OP_M) {
                for (int k = 0; k < len; k++)
                    if (q[qi + k] != t[ti + k] || q[qi + k] > 3) nm++;
                qi += len;
                ti += len;
            } else if (op == OP_I) {
                nm += len;
                qi += len;
            } else if (op == OP_D) {
                nm += len;
                ti += len;
            } else if (op == OP_S) {
                qi += len;
            }
        }
        return nm;
    }

    // Look for mate y near alignment x (which belongs to the other mate).
    bool rescue(const Aln& x, const MateInfo& my, Aln& out) {
        const int L = my.L;
        if (L < 20) return false;
        // FR: if x is forward, y is reverse and downstream; else y forward upstream.
        int ystrand = x.strand ? 0 : 1;
        const Contig& c = ref.ctgs[x.ctg];
        int64_t cb = c.off, ce = (int64_t)c.off + c.len;
        int64_t wb, we;
        int maxi = ins.max_ins();
        if (x.strand == 0) {
            wb = x.rpos;
            we = (int64_t)x.rpos + maxi;
        } else {
            wb = (int64_t)x.rend - maxi;
            we = x.rend;
        }
        wb = std::max(wb, cb);
        we = std::min(we, ce);
        if (we - wb < L) return false;
        const uint8_t* q = my.q[ystrand].data();
        const uint8_t* t = ref.seq.data() + wb;
        int W = (int)(we - wb);
        const int k = P.rescue_k;
        const uint32_t kmask = (1u << (2 * k)) - 1;
        // k-mers of the read in a small open-addressing table
        static thread_local std::vector<uint32_t> tkey, tpos;
        static thread_local std::vector<uint16_t> votes;
        const int TS = 1024;
        tkey.assign(TS, 0xffffffffu);
        tpos.assign(TS, 0);
        uint32_t km = 0;
        int l = 0;
        for (int i = 0; i < L; i++) {
            if (q[i] > 3) {
                l = 0;
                continue;
            }
            km = ((km << 2) | q[i]) & kmask;
            if (++l < k) continue;
            uint32_t hsh = (km * 2654435761u) >> 22;
            for (int pr = 0; pr < TS; pr++) {
                uint32_t sl = (hsh + pr) & (TS - 1);
                if (tkey[sl] == 0xffffffffu) {
                    tkey[sl] = km;
                    tpos[sl] = i + 1 - k;
                    break;
                }
                if (tkey[sl] == km) {
                    tpos[sl] = 0xffff;  // repeated inside the read: ambiguous
                    break;
                }
            }
        }
        int ND = W + L;
        votes.assign(ND, 0);
        km = 0;
        l = 0;
        int best_v = 0, best_d = 0;
        for (int j = 0; j < W; j++) {
            if (t[j] > 3) {
                l = 0;
                continue;
            }
            km = ((km << 2) | t[j]) & kmask;
            if (++l < k) continue;
            uint32_t hsh = (km * 2654435761u) >> 22;
            for (int pr = 0; pr < TS; pr++) {
                uint32_t sl = (hsh + pr) & (TS - 1);
                if (tkey[sl] == 0xffffffffu) break;
                if (tkey[sl] == km) {
                    if (tpos[sl] != 0xffff) {
                        int d = (j + 1 - k) - (int)tpos[sl] + L;
                        if (d >= 0 && d < ND) {
                            int v = ++votes[d];
                            if (v > best_v) {
                                best_v = v;
                                best_d = d;
                            }
                        }
                    }
                    break;
                }
            }
        }
        if (best_v < 2) return false;
        int d0 = best_d - L;
        // collect the diagonal range supported near the best one
        int dlo = d0, dhi = d0;
        for (int d = std::max(0, best_d - 12); d <= std::min(ND - 1, best_d + 12); d++)
            if (votes[d] >= 2) {
                dlo = std::min(dlo, d - L);
                dhi = std::max(dhi, d - L);
            }
        dlo -= P.band_pad;
        dhi += P.band_pad;
        DPOut o;
        int s = band_dp(q, L, t, W, dlo, dhi, sc, DP_RSTART_FREE | DP_REND_FREE | DP_QSTART_CLIP | DP_QEND_CLIP, dp,
                        &o, &out.cigar, qscore(my, ystrand));
        if (s <= INT_MIN / 4 || o.te - o.tb <= 0) return false;
        if (s < my.max_score / 3) return false;
        out.strand = ystrand;
        out.has_cigar = true;
        out.rpos = (uint32_t)(wb + o.tb);
        out.rend = (uint32_t)(wb + o.te);
        out.score = s;
        out.ctg = x.ctg;
        out.nm = count_nm(q, ref.seq.data() + out.rpos, out.cigar);
        return true;
    }

    // Insert size of an FR pair, or -1 if the orientation/contig is wrong.
    int pair_isize(const Aln& a, const Aln& b) const {
        if (a.ctg != b.ctg || a.strand == b.strand) return -1;
        const Aln& f = a.strand == 0 ? a : b;
        const Aln& r = a.strand == 0 ? b : a;
        if (r.rend <= f.rpos) return -1;
        if (r.rpos + 0 < f.rpos && r.rend < f.rend) return -1;  // reverse mate entirely upstream
        return (int)(r.rend - f.rpos);
    }

    struct PairResult {
        int ia = -1, ib = -1;  // chosen alignment index per mate (-1 unmapped)
        bool proper = false;
        int mapq_a = 0, mapq_b = 0;
    };

    static int to_mapq(double num, double other) {
        // num: mass of the chosen placement, other: mass of everything else
        if (other <= 0) return 60;
        double p_wrong = other / (num + other);
        if (p_wrong <= 1e-6) return 60;
        int q = (int)(-10.0 * log10(p_wrong) + 0.5);
        return std::max(0, std::min(60, q));
    }

    // Unnormalised log masses for alternative placements not represented by alignments.
    double null_score(const MateInfo& m) const { return P.lambda * (P.null_frac * m.max_score); }

    void pair_up(MateInfo& A, MateInfo& B, PairResult& pr) {
        // rescue: for good alignments of one mate, look for the other mate nearby
        for (int side = 0; side < 2; side++) {
            MateInfo& X = side ? B : A;
            MateInfo& Y = side ? A : B;
            if (X.alns.empty()) continue;
            int best = X.alns[0].score;
            int nx = (int)X.alns.size();
            int tried = 0;
            for (int i = 0; i < nx && tried < 4; i++) {
                const Aln& x = X.alns[i];
                if (x.score < best - 30) break;
                bool has = false;
                for (auto& y : Y.alns) {
                    int is = pair_isize(x, y);
                    if (is > 0 && is <= ins.max_ins()) {
                        has = true;
                        break;
                    }
                }
                if (has) continue;
                tried++;
                Aln r;
                if (rescue(x, Y, r)) {
                    Y.alns.push_back(std::move(r));
                }
            }
            if (tried) finalize_alns(Y);
        }
        const double lam = P.lambda;
        int na = (int)A.alns.size(), nb = (int)B.alns.size();
        if (na == 0 && nb == 0) return;
        // reference point for exponentials
        double ref_ll = 0;
        if (na) ref_ll += lam * A.alns[0].score;
        if (nb) ref_ll += lam * B.alns[0].score;
        auto se_mass = [&](const MateInfo& M, std::vector<double>& m) {
            m.resize(M.alns.size());
            double z = 0;
            double top = M.alns.empty() ? 0 : lam * M.alns[0].score;
            for (size_t i = 0; i < M.alns.size(); i++) {
                double d = lam * M.alns[i].score - top;
                m[i] = d < -40 ? 0.0 : exp(d);
                z += m[i];
            }
            z += M.n_extra * 1.0;  // unaligned loci assumed as good as the best
            z += exp(null_score(M) - top);
            return z;
        };
        std::vector<double> ma, mb;
        double za = na ? se_mass(A, ma) : 1.0;
        double zb = nb ? se_mass(B, mb) : 1.0;
        if (na == 0 || nb == 0) {
            // single mate mapped
            if (na) {
                pr.ia = 0;
                pr.mapq_a = to_mapq(ma[0], za - ma[0]);
            }
            if (nb) {
                pr.ib = 0;
                pr.mapq_b = to_mapq(mb[0], zb - mb[0]);
            }
            return;
        }
        // proper pairs
        double best_pair = -1e300;
        int bi = -1, bj = -1;
        std::vector<double> pa(na, 0.0), pb(nb, 0.0);  // pair mass by mate alignment
        double zpair = 0;
        // B's alignments by position; each A alignment scans only its insert window
        border.resize(nb);
        for (int j = 0; j < nb; j++) border[j] = j;
        std::sort(border.begin(), border.end(), [&](int x, int y) { return B.alns[x].rpos < B.alns[y].rpos; });
        bpos.resize(nb);
        for (int j = 0; j < nb; j++) bpos[j] = B.alns[border[j]].rpos;
        const int64_t maxi = ins.max_ins();
        for (int i = 0; i < na; i++) {
            const Aln& x = A.alns[i];
            int64_t lo = x.strand == 0 ? (int64_t)x.rpos - B.L - 64 : (int64_t)x.rend - maxi - 64;
            int64_t hi = x.strand == 0 ? (int64_t)x.rpos + maxi + 64 : (int64_t)x.rend + 64;
            size_t j0 = std::lower_bound(bpos.begin(), bpos.end(), (uint32_t)std::max<int64_t>(0, lo)) - bpos.begin();
            for (size_t jj = j0; jj < (size_t)nb && (int64_t)bpos[jj] <= hi; jj++) {
                int j = border[jj];
                int is = pair_isize(A.alns[i], B.alns[j]);
                if (is <= 0 || is > ins.max_ins()) continue;
                double ll = lam * (A.alns[i].score + B.alns[j].score) + ins.loglik(is) - ref_ll;
                double m = exp(ll);
                zpair += m;
                pa[i] += m;
                pb[j] += m;
                if (ll > best_pair) {
                    best_pair = ll;
                    bi = i;
                    bj = j;
                }
            }
        }
        double upen = exp(-P.unpaired_pen);
        // unpaired model: independent placements, scaled masses relative to ref_ll
        double zunp = upen * za * zb;
        double best_unp = log(upen) + log(ma[0]) + log(mb[0]);
        double ztot = zpair + zunp;
        if (bi >= 0 && best_pair >= best_unp) {
            pr.ia = bi;
            pr.ib = bj;
            pr.proper = true;
        } else {
            pr.ia = 0;
            pr.ib = 0;
            pr.proper = false;
            int is = pair_isize(A.alns[0], B.alns[0]);
            if (is > 0 && is <= ins.max_ins()) pr.proper = true;
        }
        double num_a = pa[pr.ia] + upen * ma[pr.ia] * zb;
        double num_b = pb[pr.ib] + upen * mb[pr.ib] * za;
        pr.mapq_a = to_mapq(num_a, std::max(0.0, ztot - num_a));
        pr.mapq_b = to_mapq(num_b, std::max(0.0, ztot - num_b));
    }

    void write_sam(OutBuf& o, const Read& rd, const MateInfo& mi, int ai, int flag_mate, const MateInfo& mo, int bi,
                   bool proper, int mapq) {
        const Aln* a = ai >= 0 ? &mi.alns[ai] : nullptr;
        const Aln* b = bi >= 0 ? &mo.alns[bi] : nullptr;
        int flag = 1 | flag_mate;
        if (proper && a && b) flag |= 2;
        if (!a) flag |= 4;
        if (!b) flag |= 8;
        if (a && a->strand) flag |= 0x10;
        if (b && b->strand) flag |= 0x20;
        o.put(rd.name);
        o.putc('\t');
        o.put_int(flag);
        o.putc('\t');
        const Aln* pos_src = a ? a : b;
        if (pos_src) {
            const Contig& c = ref.ctgs[pos_src->ctg];
            o.put(c.name);
            o.putc('\t');
            o.put_int((int64_t)pos_src->rpos - c.off + 1);
        } else {
            o.put("*\t0", 3);
        }
        o.putc('\t');
        o.put_int(a ? mapq : 0);
        o.putc('\t');
        if (a)
            cigar_str(a->cigar, o);
        else
            o.putc('*');
        o.putc('\t');
        // mate fields
        const Aln* m_src = b ? b : a;
        if (m_src) {
            if (pos_src && m_src->ctg == pos_src->ctg)
                o.putc('=');
            else
                o.put(ref.ctgs[m_src->ctg].name);
            o.putc('\t');
            o.put_int((int64_t)m_src->rpos - ref.ctgs[m_src->ctg].off + 1);
        } else {
            o.put("*\t0", 3);
        }
        o.putc('\t');
        int64_t tlen = 0;
        if (a && b && a->ctg == b->ctg) {
            int64_t lo = std::min(a->rpos, b->rpos), hi = std::max(a->rend, b->rend);
            tlen = hi - lo;
            if (a->rpos > b->rpos || (a->rpos == b->rpos && (flag_mate & 0x80))) tlen = -tlen;
        }
        o.put_int(tlen);
        o.putc('\t');
        if (a && a->strand) {
            int L = (int)rd.seq.size();
            static const char comp[] = "TGCAN";
            for (int i = L - 1; i >= 0; i--) o.putc(comp[std::min<int>(g_nt4[(uint8_t)rd.seq[i]], 4)]);
            o.putc('\t');
            for (int i = L - 1; i >= 0; i--) o.putc(rd.qual[i]);
        } else {
            if (rd.seq.empty()) {
                o.put("*\t*", 3);
            } else {
                o.put(rd.seq);
                o.putc('\t');
                o.put(rd.qual);
            }
        }
        if (a) {
            o.put("\tNM:i:", 6);
            o.put_int(a->nm);
            o.put("\tAS:i:", 6);
            o.put_int(a->score);
        }
        o.putc('\n');
    }

    void map_pair(const Read& r1, const Read& r2, OutBuf& o) {
        MateInfo A, B;
        encode(r1, A);
        encode(r2, B);
        map_single(A);
        map_single(B);
        PairResult pr;
        pair_up(A, B, pr);
        if (pr.ia >= 0) ensure_cigar(A, A.alns[pr.ia]);
        if (pr.ib >= 0) ensure_cigar(B, B.alns[pr.ib]);
        write_sam(o, r1, A, pr.ia, 0x40, B, pr.ib, pr.proper, pr.mapq_a);
        write_sam(o, r2, B, pr.ib, 0x80, A, pr.ia, pr.proper, pr.mapq_b);
    }

    void map_single_end(const Read& r, OutBuf& o) {
        MateInfo A, B;
        encode(r, A);
        map_single(A);
        int ia = -1, mq = 0;
        if (!A.alns.empty()) {
            std::vector<double> m(A.alns.size());
            double top = P.lambda * A.alns[0].score, z = 0;
            for (size_t i = 0; i < A.alns.size(); i++) z += (m[i] = exp(P.lambda * A.alns[i].score - top));
            z += A.n_extra + exp(null_score(A) - top);
            ia = 0;
            mq = to_mapq(m[0], z - m[0]);
            ensure_cigar(A, A.alns[0]);
        }
        OutBuf tmp;
        write_sam(tmp, r, A, ia, 0, B, -1, false, mq);
        // drop the pair flags (0x1, 0x8) and mate columns for single-end output
        size_t t1 = tmp.s.find('\t'), t2 = tmp.s.find('\t', t1 + 1);
        int flag = atoi(tmp.s.c_str() + t1 + 1) & ~(0x1 | 0x8 | 0x20);
        o.put(tmp.s.data(), t1 + 1);
        o.put_int(flag);
        o.put(tmp.s.data() + t2, tmp.s.size() - t2);
    }

    // For insert size estimation: isize of a confidently, uniquely mapped FR pair, else -1.
    std::vector<double> qn = std::vector<double>(128, 0.0), qx = std::vector<double>(128, 0.0);
    void tally_quals(const Read& rd, const MateInfo& mi, const Aln& a) {
        const int L = mi.L;
        const uint8_t* q = mi.q[a.strand].data();
        const uint8_t* t = ref.seq.data() + a.rpos;
        int qi = 0, ti = 0;
        for (uint32_t x : a.cigar) {
            int op = x & 0xf, len = x >> 4;
            if (op == OP_M) {
                for (int k = 0; k < len; k++) {
                    int pos = qi + k;
                    int orig = a.strand ? L - 1 - pos : pos;
                    int qv = std::max(0, std::min(127, (int)(uint8_t)rd.qual[orig] - 33));
                    if (q[pos] > 3 || t[ti + k] > 3) continue;
                    qn[qv] += 1;
                    if (q[pos] != t[ti + k]) qx[qv] += 1;
                }
                qi += len;
                ti += len;
            } else if (op == OP_I || op == OP_S) {
                qi += len;
            } else if (op == OP_D) {
                ti += len;
            }
        }
    }

    int probe_pair(const Read& r1, const Read& r2) {
        MateInfo A, B;
        encode(r1, A);
        encode(r2, B);
        map_single(A);
        map_single(B);
        if (A.alns.empty() || B.alns.empty()) return -1;
        if (A.n_extra || B.n_extra) return -1;
        if (A.alns.size() > 1 && A.alns[1].score > A.alns[0].score - 20) return -1;
        if (B.alns.size() > 1 && B.alns[1].score > B.alns[0].score - 20) return -1;
        if (A.alns[0].score < A.max_score * 0.6 || B.alns[0].score < B.max_score * 0.6) return -1;
        if (A.alns[0].ctg != B.alns[0].ctg || A.alns[0].strand == B.alns[0].strand) return -1;
        ensure_cigar(A, A.alns[0]);
        ensure_cigar(B, B.alns[0]);
        const Aln& a = A.alns[0];
        const Aln& b = B.alns[0];
        const Aln& f = a.strand == 0 ? a : b;
        const Aln& r = a.strand == 0 ? b : a;
        if (r.rend <= f.rpos) return -1;
        int is = (int)(r.rend - f.rpos);
        if (is > 20000) return -1;
        tally_quals(r1, A, a);
        tally_quals(r2, B, b);
        return is;
    }
};
