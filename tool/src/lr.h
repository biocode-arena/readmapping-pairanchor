// Long-read mapping: minimizer anchors, collinear chaining, DP between anchors.
#pragma once
#include "align.h"
#include "fastq.h"
#include "index.h"

struct LRParams {
    int k = 15, w = 10;
    uint32_t max_occ = 200;
    int max_gap = 10000;  // largest gap bridged inside a chain
    int bw = 500;         // largest diagonal drift between chained anchors
    int lookback = 60;
    double anchor_budget = 0.5;  // anchors per read base
    double tie_frac = 0.98;      // unaligned rival chains this close count as equal placements
    double min_chain_score = 40;
    int ext_pad = 60;     // band slack for end extension
    int gap_pad = 30;     // band slack for gap filling
    Scoring sc;
    LRParams() {
        sc.ma = 2;
        sc.mm = 4;
        sc.go = 4;
        sc.ge = 2;
        sc.clip = 20;
        sc.nmm = 1;
    }
};

struct Anchor {
    uint32_t r;  // global ref position of the k-mer
    int32_t q;   // position on the oriented read
    int32_t ctg;
};

struct Chain {
    int strand;
    double score;
    int n;
    int32_t qs, qe;
    uint32_t rs, re;
    int ctg;
    std::vector<Anchor> a;  // in increasing order
};

struct LRWorker {
    const Reference& ref;
    const MinimizerIndex& idx;
    const LRParams& P;
    DPBuf dp;
    std::vector<Minimizer> mins;
    std::vector<Anchor> anc[2];
    std::vector<double> f;
    std::vector<int> pr;
    std::vector<uint8_t> used;
    struct MOcc {
        const uint64_t* occ;
        uint32_t n;
        uint32_t mi;
    };
    std::vector<MOcc> mocc;

    LRWorker(const Reference& r, const MinimizerIndex& i, const LRParams& p) : ref(r), idx(i), P(p) {}

    void chain_strand(int strand, std::vector<Anchor>& a, std::vector<Chain>& out) {
        const int n = (int)a.size();
        if (n == 0) return;
        std::sort(a.begin(), a.end(), [](const Anchor& x, const Anchor& y) {
            return x.r < y.r || (x.r == y.r && x.q < y.q);
        });
        f.assign(n, 0);
        pr.assign(n, -1);
        const int k = P.k;
        for (int i = 0; i < n; i++) {
            double best = k;
            int bj = -1;
            int lo = std::max(0, i - P.lookback);
            for (int j = i - 1; j >= lo; j--) {
                int64_t dr = (int64_t)a[i].r - a[j].r;
                if (dr > P.max_gap) break;
                int64_t dq = (int64_t)a[i].q - a[j].q;
                if (dr <= 0 || dq <= 0 || dq > P.max_gap) continue;
                if (a[j].ctg != a[i].ctg) continue;
                int64_t dd = dr > dq ? dr - dq : dq - dr;
                if (dd > P.bw) continue;
                int64_t mn = std::min(dr, dq);
                double alpha = mn < k ? (double)mn : (double)k;
                double beta = dd == 0 ? 0.0 : 0.01 * k * dd + 0.5 * log2((double)dd);
                double s = f[j] + alpha - beta;
                if (s > best) {
                    best = s;
                    bj = j;
                }
            }
            f[i] = best;
            pr[i] = bj;
        }
        // extract chains from best ends
        std::vector<int> order(n);
        for (int i = 0; i < n; i++) order[i] = i;
        std::sort(order.begin(), order.end(), [&](int x, int y) { return f[x] > f[y]; });
        used.assign(n, 0);
        std::vector<int> path;
        for (int oi = 0; oi < n; oi++) {
            int i = order[oi];
            if (used[i]) continue;
            if (f[i] < P.min_chain_score) break;
            path.clear();
            int j = i;
            double stop_f = 0;
            while (j >= 0 && !used[j]) {
                path.push_back(j);
                used[j] = 1;
                j = pr[j];
            }
            if (j >= 0) stop_f = f[j];
            double sc = f[i] - stop_f;
            if (sc < P.min_chain_score) continue;
            Chain c;
            c.strand = strand;
            c.score = sc;
            c.n = (int)path.size();
            c.a.reserve(path.size());
            for (int x = (int)path.size() - 1; x >= 0; x--) c.a.push_back(a[path[x]]);
            c.qs = c.a.front().q;
            c.qe = c.a.back().q + k;
            c.rs = c.a.front().r;
            c.re = c.a.back().r + k;
            c.ctg = c.a.front().ctg;
            out.push_back(std::move(c));
        }
    }

    // Score of an alignment (CIGAR at rstart) with the long-read scoring.
    int aln_score(const Chain& c, const std::vector<uint8_t>& q, uint32_t rstart, const std::vector<uint32_t>& cigar) {
        (void)c;
        const uint8_t* R = ref.seq.data();
        int sc_ = 0, qi = 0;
        int64_t ti = rstart;
        for (uint32_t x : cigar) {
            int op = x & 0xf, len = x >> 4;
            if (op == OP_M) {
                for (int t = 0; t < len; t++) sc_ += (q[qi + t] == R[ti + t] && q[qi + t] < 4) ? P.sc.ma : -P.sc.mm;
                qi += len;
                ti += len;
            } else if (op == OP_I) {
                sc_ -= P.sc.go + P.sc.ge * len;
                qi += len;
            } else if (op == OP_D) {
                sc_ -= P.sc.go + P.sc.ge * len;
                ti += len;
            } else {
                qi += len;
            }
        }
        return sc_;
    }

    // Absorb chains collinear with the best one (split by a repeat gap) into it.
    void merge_collinear(std::vector<Chain>& chains) {
        Chain& c = chains[0];
        std::vector<char> gone(chains.size(), 0);
        for (bool merged = true; merged;) {
            merged = false;
            for (size_t i = 1; i < chains.size(); i++) {
                if (gone[i]) continue;
                const Chain& d = chains[i];
                if (d.strand != c.strand || d.ctg != c.ctg) continue;
                int64_t dq, dr;
                bool after = d.qs >= c.qe - P.k && (int64_t)d.rs >= (int64_t)c.re - P.k;
                bool before = d.qe <= c.qs + P.k && (int64_t)d.re <= (int64_t)c.rs + P.k;
                if (after) {
                    dq = (int64_t)d.qs - c.qe;
                    dr = (int64_t)d.rs - c.re;
                } else if (before) {
                    dq = (int64_t)c.qs - d.qe;
                    dr = (int64_t)c.rs - d.re;
                } else {
                    continue;
                }
                int64_t dd = dr > dq ? dr - dq : dq - dr;
                if (dd > std::max<int64_t>(1000, std::max(dq, dr) / 5) || std::max(dq, dr) > 50000) continue;
                std::vector<Anchor> na;
                na.reserve(c.a.size() + d.a.size());
                if (after) {
                    na = c.a;
                    na.insert(na.end(), d.a.begin(), d.a.end());
                } else {
                    na = d.a;
                    na.insert(na.end(), c.a.begin(), c.a.end());
                }
                c.a.swap(na);
                c.score += d.score;
                c.n += d.n;
                c.qs = std::min(c.qs, d.qs);
                c.qe = std::max(c.qe, d.qe);
                c.rs = std::min(c.rs, d.rs);
                c.re = std::max(c.re, d.re);
                gone[i] = 1;
                merged = true;
            }
        }
        size_t o = 1;
        for (size_t i = 1; i < chains.size(); i++)
            if (!gone[i]) {
                if (o != i) chains[o] = std::move(chains[i]);
                o++;
            }
        chains.resize(o);
    }

    // Build the CIGAR of a chain; returns the alignment start (global) and fills cigar.
    bool align_chain(const Chain& c, const std::vector<uint8_t>& q, uint32_t& rstart, std::vector<uint32_t>& cigar,
                     int& nm_out) {
        const int L = (int)q.size();
        const int k = P.k;
        const Contig& ct = ref.ctgs[c.ctg];
        const int64_t cb = ct.off, ce = (int64_t)ct.off + ct.len;
        struct Block {
            int32_t q;
            int64_t r;
            int32_t len;
        };
        std::vector<Block> bl;
        for (auto& x : c.a) {
            if (bl.empty()) {
                bl.push_back({x.q, (int64_t)x.r, k});
                continue;
            }
            Block& B = bl.back();
            if ((int64_t)x.r - x.q == B.r - B.q && x.q <= B.q + B.len) {
                B.len = std::max(B.len, x.q + k - B.q);
            } else if (x.q >= B.q + B.len && (int64_t)x.r >= B.r + B.len) {
                bl.push_back({x.q, (int64_t)x.r, k});
            }
        }
        cigar.clear();
        std::vector<uint32_t> tmp;
        const uint8_t* R = ref.seq.data();
        // left extension (reversed sequences)
        int32_t q0 = bl[0].q;
        int64_t r0 = bl[0].r;
        int64_t astart = r0;
        if (q0 > 0) {
            int ql = std::min(q0, 20000);
            int64_t tl = std::min<int64_t>(r0 - cb, (int64_t)ql + P.ext_pad * 2);
            std::vector<uint8_t> rq(ql), rt(tl);
            for (int i = 0; i < ql; i++) rq[i] = q[q0 - 1 - i];
            for (int64_t i = 0; i < tl; i++) rt[i] = R[r0 - 1 - i];
            DPOut o;
            int s = INT_MIN / 2;
            if (tl > 0)
                s = band_dp(rq.data(), ql, rt.data(), (int)tl, -P.ext_pad, P.ext_pad, P.sc, DP_REND_FREE | DP_QEND_CLIP,
                            dp, &o, &tmp);
            if (s > INT_MIN / 4 && o.qe > 0) {
                // tmp is in reversed coordinates: reverse it
                int clip = q0 - o.qe;
                cigar_push(cigar, OP_S, clip);
                for (int i = (int)tmp.size() - 1; i >= 0; i--)
                    if ((tmp[i] & 0xf) != OP_S) cigar_push(cigar, tmp[i] & 0xf, tmp[i] >> 4);
                astart = r0 - o.te;
            } else {
                cigar_push(cigar, OP_S, q0);
            }
        }
        for (size_t b = 0; b < bl.size(); b++) {
            if (b > 0) {
                const Block& A = bl[b - 1];
                const Block& B = bl[b];
                int32_t qa = A.q + A.len;
                int64_t ra = A.r + A.len;
                int dq = B.q - qa;
                int64_t dr = B.r - ra;
                if (dq == 0 && dr == 0) {
                } else if (dq == 0) {
                    cigar_push(cigar, OP_D, (uint32_t)dr);
                } else if (dr == 0) {
                    cigar_push(cigar, OP_I, dq);
                } else {
                    int64_t diff = dr - dq;
                    int dlo = (int)std::min<int64_t>(0, diff) - P.gap_pad;
                    int dhi = (int)std::max<int64_t>(0, diff) + P.gap_pad;
                    int64_t cells = (int64_t)dq * (dhi - dlo + 1);
                    int s = INT_MIN / 2;
                    if (cells < 40000000LL)
                        s = band_dp(q.data() + qa, dq, R + ra, (int)dr, dlo, dhi, P.sc, 0, dp, nullptr, &tmp);
                    if (s > INT_MIN / 4) {
                        cigar_append(cigar, tmp);
                    } else {
                        int m = (int)std::min<int64_t>(dq, dr);
                        cigar_push(cigar, OP_M, m);
                        if (dq > m) cigar_push(cigar, OP_I, dq - m);
                        if (dr > m) cigar_push(cigar, OP_D, (uint32_t)(dr - m));
                    }
                }
            }
            cigar_push(cigar, OP_M, bl[b].len);
        }
        // right extension
        const Block& Z = bl.back();
        int32_t qe = Z.q + Z.len;
        int64_t re = Z.r + Z.len;
        if (qe < L) {
            int ql = std::min(L - qe, 20000);
            int64_t tl = std::min<int64_t>(ce - re, (int64_t)ql + P.ext_pad * 2);
            DPOut o;
            int s = INT_MIN / 2;
            if (tl > 0)
                s = band_dp(q.data() + qe, ql, R + re, (int)tl, -P.ext_pad, P.ext_pad, P.sc, DP_REND_FREE | DP_QEND_CLIP,
                            dp, &o, &tmp);
            if (s > INT_MIN / 4 && o.qe > 0) {
                for (uint32_t x : tmp)
                    if ((x & 0xf) != OP_S) cigar_push(cigar, x & 0xf, x >> 4);
                cigar_push(cigar, OP_S, L - qe - o.qe);
            } else {
                cigar_push(cigar, OP_S, L - qe);
            }
        }
        // trim leading/trailing deletions or insertions next to clips
        rstart = (uint32_t)astart;
        if (cigar_query_len(cigar) != L) return false;
        // NM
        int nm = 0, qi = 0;
        int64_t ti = astart;
        for (uint32_t x : cigar) {
            int op = x & 0xf, len = x >> 4;
            if (op == OP_M) {
                for (int t = 0; t < len; t++)
                    if (q[qi + t] != R[ti + t] || q[qi + t] > 3) nm++;
                qi += len;
                ti += len;
            } else if (op == OP_I) {
                nm += len;
                qi += len;
            } else if (op == OP_D) {
                nm += len;
                ti += len;
            } else {
                qi += len;
            }
        }
        nm_out = nm;
        return true;
    }

    void map_read(const Read& rd, OutBuf& o) {
        const int L = (int)rd.seq.size();
        std::vector<uint8_t> q[2];
        q[0].resize(L);
        q[1].resize(L);
        for (int i = 0; i < L; i++) {
            uint8_t c = g_nt4[(uint8_t)rd.seq[i]];
            q[0][i] = c;
            q[1][L - 1 - i] = c > 3 ? 4 : 3 - c;
        }
        mins.clear();
        sketch(q[0].data(), L, P.k, P.w, 0, mins);
        anc[0].clear();
        anc[1].clear();
        // Use minimizers from the rarest up, within an anchor budget.
        mocc.clear();
        for (uint32_t x = 0; x < mins.size(); x++) {
            uint32_t n;
            const uint64_t* occ = idx.lookup(mins[x].h, &n);
            if (n == 0 || n > P.max_occ) continue;
            mocc.push_back({occ, n, x});
        }
        std::sort(mocc.begin(), mocc.end(), [](const MOcc& a, const MOcc& b) { return a.n < b.n; });
        size_t budget = std::max<size_t>(2000, (size_t)(L * P.anchor_budget));
        size_t total = 0;
        for (auto& mo : mocc) {
            if (mo.n > 1 && total + mo.n > budget) break;
            total += mo.n;
            const Minimizer& m = mins[mo.mi];
            const uint64_t* occ = mo.occ;
            uint32_t n = mo.n;
            for (uint32_t t = 0; t < n; t++) {
                uint32_t v = (uint32_t)occ[t];
                uint32_t rpos = v >> 1;
                int strand = (int)(v & 1) != (int)m.strand;
                int32_t qp = strand ? L - (int32_t)m.pos - P.k : (int32_t)m.pos;
                anc[strand].push_back({rpos, qp, ref.contig_of(rpos)});
            }
        }
        std::vector<Chain> chains;
        chain_strand(0, anc[0], chains);
        chain_strand(1, anc[1], chains);
        std::sort(chains.begin(), chains.end(), [](const Chain& a, const Chain& b) { return a.score > b.score; });
        if (!chains.empty()) merge_collinear(chains);
        int mapq = 0;
        uint32_t rstart = 0;
        std::vector<uint32_t> cigar;
        int nm = 0;
        bool ok = false;
        if (!chains.empty()) {
            size_t ci = 0;
            double s2 = 0;
            std::vector<size_t> rivals;  // near-equal chains over the same read region
            int n_more = 0;              // further near-equal chains, not aligned
            for (size_t i = 1; i < chains.size(); i++) {
                const Chain& d = chains[i];
                const Chain& c0 = chains[0];
                int32_t ov = std::min(c0.qe, d.qe) - std::max(c0.qs, d.qs);
                int32_t mn = std::min(c0.qe - c0.qs, d.qe - d.qs);
                if (ov > 0 && ov * 2 >= mn) {
                    s2 = std::max(s2, d.score);
                    if (d.score >= std::min(0.9, P.tie_frac) * c0.score) {
                        if (rivals.size() < 5)
                            rivals.push_back(i);
                        else if (d.score >= P.tie_frac * c0.score)
                            n_more++;
                    }
                }
            }
            double frac = 1.0 - s2 / chains[0].score;
            mapq = (int)(200.0 * frac + 0.5);
            if (chains[0].n < 10) mapq = mapq * chains[0].n / 10;
            mapq = std::max(0, std::min(60, mapq));
            ok = align_chain(chains[0], q[chains[0].strand], rstart, cigar, nm);
            if (ok && !rivals.empty()) {
                // Break near-ties by base-level alignment score; MAPQ from the
                // posterior of the best over all near-equal placements.
                std::vector<int> as_all;
                int best_as = aln_score(chains[0], q[chains[0].strand], rstart, cigar);
                as_all.push_back(best_as);
                for (size_t r : rivals) {
                    uint32_t rs2;
                    std::vector<uint32_t> cg2;
                    int nm2;
                    if (!align_chain(chains[r], q[chains[r].strand], rs2, cg2, nm2)) continue;
                    int as = aln_score(chains[r], q[chains[r].strand], rs2, cg2);
                    as_all.push_back(as);
                    if (as > best_as) {
                        best_as = as;
                        ci = r;
                        rstart = rs2;
                        cigar.swap(cg2);
                        nm = nm2;
                    }
                }
                if (as_all.size() > 1) {
                    // unaligned near-equal chains weigh like the aligned rivals on average
                    double z = 0, zr = 0;
                    for (int as : as_all) z += exp(0.5 * std::min(0, as - best_as));
                    zr = z - 1.0;
                    z += n_more * zr / (double)(as_all.size() - 1);
                    double p_wrong = std::max(0.0, (z - 1.0) / z);
                    mapq = p_wrong <= 1e-6 ? 60 : std::max(0, std::min(60, (int)(-10.0 * log10(p_wrong) + 0.5)));
                }
            }
            const Chain& c = chains[ci];
            if (ok) {
                const Contig& ct = ref.ctgs[c.ctg];
                o.put(rd.name);
                o.putc('\t');
                o.put_int(c.strand ? 16 : 0);
                o.putc('\t');
                o.put(ct.name);
                o.putc('\t');
                o.put_int((int64_t)rstart - ct.off + 1);
                o.putc('\t');
                o.put_int(mapq);
                o.putc('\t');
                cigar_str(cigar, o);
                o.put("\t*\t0\t0\t");
                if (c.strand) {
                    static const char comp[] = "TGCAN";
                    for (int i = L - 1; i >= 0; i--) o.putc(comp[std::min<int>(g_nt4[(uint8_t)rd.seq[i]], 4)]);
                    o.putc('\t');
                    for (int i = L - 1; i >= 0; i--) o.putc(rd.qual[i]);
                } else {
                    o.put(rd.seq);
                    o.putc('\t');
                    o.put(rd.qual);
                }
                o.put("\tNM:i:");
                o.put_int(nm);
                o.put("\ts1:i:");
                o.put_int((int64_t)c.score);
                o.put("\ts2:i:");
                o.put_int((int64_t)s2);
                o.putc('\n');
            }
        }
        if (!ok) {
            o.put(rd.name);
            o.put("\t4\t*\t0\t0\t*\t*\t0\t0\t");
            if (rd.seq.empty()) {
                o.put("*\t*", 3);
            } else {
                o.put(rd.seq);
                o.putc('\t');
                o.put(rd.qual);
            }
            o.putc('\n');
        }
    }
};

static void run_long(const Reference& ref, const std::vector<std::string>& files, const std::string& tech, FILE* out,
                     int nthreads, const std::string& helper) {
    LRParams P;
    P.anchor_budget = env_param("ANCHOR_BUDGET", P.anchor_budget);
    P.lookback = (int)env_param("LOOKBACK", P.lookback);
    P.tie_frac = env_param("TIE_FRAC", P.tie_frac);
    if (tech == "hifi" || tech == "pacbio") {
        P.k = 19;
        P.w = 15;
        P.sc.mm = 4;
    } else {
        P.k = 15;
        P.w = 10;
    }
    MinimizerIndex idx;
    idx.build(ref, P.k, P.w, nthreads);
    // occurrence cutoff: ignore the most repetitive 0.02% of distinct minimizers
    {
        std::vector<uint32_t> counts;
        size_t i = 0, n = idx.entries.size();
        while (i < n) {
            size_t j = i + 1;
            uint32_t chk = (uint32_t)(idx.entries[i] >> 32);
            while (j < n && (uint32_t)(idx.entries[j] >> 32) == chk) j++;
            counts.push_back((uint32_t)(j - i));
            i = j;
        }
        if (!counts.empty()) {
            size_t pos = (size_t)(counts.size() * (1.0 - 2e-4));
            std::nth_element(counts.begin(), counts.begin() + pos, counts.end());
            uint32_t c = counts[pos];
            P.max_occ = std::max<uint32_t>(10, std::min<uint32_t>(c, 1000));
        }
    }
    LOG("long-read index k=%d w=%d: %zu minimizers, max_occ %u", P.k, P.w, idx.entries.size(), P.max_occ);
    FastqReader rdr;
    rdr.open(files[0], helper);
    std::mutex in_mtx, out_mtx;
    std::atomic<size_t> n_done(0);
    auto work = [&]() {
        LRWorker w(ref, idx, P);
        std::vector<Read> batch;
        OutBuf o;
        for (;;) {
            batch.clear();
            {
                std::lock_guard<std::mutex> lk(in_mtx);
                size_t bases = 0;
                while (batch.size() < 64 && bases < 2000000) {
                    batch.emplace_back();
                    if (!rdr.next(batch.back())) {
                        batch.pop_back();
                        break;
                    }
                    bases += batch.back().seq.size();
                }
            }
            if (batch.empty()) break;
            o.s.clear();
            for (auto& r : batch) w.map_read(r, o);
            {
                std::lock_guard<std::mutex> lk(out_mtx);
                fwrite(o.s.data(), 1, o.s.size(), out);
            }
            n_done += batch.size();
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nthreads; t++) th.emplace_back(work);
    for (auto& t : th) t.join();
    LOG("mapped %zu long reads", (size_t)n_done);
}
