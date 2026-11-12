// Read mapper entry point: mapper <ref.fa> <manifest.tsv> <out.sam> <threads> <helper.py>
#include "lr.h"
#include "sr.h"

double g_t0 = 0;
uint8_t g_nt4[256];
int g_force_scalar = 0;


struct Manifest {
    std::string sample, tech;
    std::vector<std::string> files;
};

static std::vector<std::string> split(const std::string& s, char d) {
    std::vector<std::string> v;
    size_t b = 0;
    for (;;) {
        size_t e = s.find(d, b);
        v.push_back(s.substr(b, e == std::string::npos ? std::string::npos : e - b));
        if (e == std::string::npos) break;
        b = e + 1;
    }
    return v;
}

static std::string trim(const std::string& s) {
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    size_t e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

static Manifest read_manifest(const std::string& path) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) die("cannot open manifest");
    std::string dir = ".";
    size_t sl = path.rfind('/');
    if (sl != std::string::npos) dir = path.substr(0, sl);
    char line[1 << 16];
    std::vector<std::string> header;
    Manifest m;
    bool got = false;
    while (fgets(line, sizeof line, f)) {
        std::string s = line;
        while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
        if (trim(s).empty()) continue;
        auto cols = split(s, '\t');
        if (header.empty()) {
            for (auto& c : cols) header.push_back(trim(c));
            continue;
        }
        if (got) continue;
        for (size_t i = 0; i < cols.size() && i < header.size(); i++) {
            std::string v = trim(cols[i]);
            if (header[i] == "sample") m.sample = v;
            if (header[i] == "tech") {
                m.tech = v;
                for (auto& ch : m.tech) ch = (char)tolower((unsigned char)ch);
            }
            if (header[i] == "files") {
                for (auto& p : split(v, ',')) {
                    std::string q = trim(p);
                    if (q.empty()) continue;
                    m.files.push_back(q[0] == '/' ? q : dir + "/" + q);
                }
            }
        }
        got = true;
    }
    fclose(f);
    if (m.files.empty()) die("manifest lists no read files");
    return m;
}

static void write_header(FILE* out, const Reference& ref) {
    OutBuf o;
    o.put("@HD\tVN:1.6\tSO:unsorted\n");
    for (auto& c : ref.ctgs) {
        o.put("@SQ\tSN:");
        o.put(c.name);
        o.put("\tLN:");
        o.put_int(c.len);
        o.putc('\n');
    }
    o.put("@PG\tID:mapper\tPN:mapper\n");
    fwrite(o.s.data(), 1, o.s.size(), out);
}

static void run_short(const Reference& ref, const Manifest& man, FILE* out, int nthreads, const std::string& helper) {
    SRParams P;
    P.threads = nthreads;
    P.k = (int)env_param("K", P.k);
    P.w = (int)env_param("W", P.w);
    P.max_occ = (uint32_t)env_param("MAX_OCC", P.max_occ);
    P.max_occ_rescue = (uint32_t)env_param("MAX_OCC_RESCUE", P.max_occ_rescue);
    P.hit_budget = (size_t)env_param("HIT_BUDGET", (double)P.hit_budget);
    P.max_cand = (int)env_param("MAX_CAND", P.max_cand);
    P.cluster_gap = (int)env_param("CLUSTER_GAP", P.cluster_gap);
    P.band_pad = (int)env_param("BAND_PAD", P.band_pad);
    P.dp_margin = (int)env_param("DP_MARGIN", P.dp_margin);
    P.lambda = env_param("LAMBDA", P.lambda);
    P.unpaired_pen = env_param("UNPAIRED_PEN", P.unpaired_pen);
    P.cov_frac = env_param("COV_FRAC", P.cov_frac);
    P.exact_rule = (int)env_param("EXACT_RULE", P.exact_rule);
    P.max_dp = (int)env_param("MAX_DP", P.max_dp);
    P.dp_margin_ub = (int)env_param("DP_MARGIN_UB", P.dp_margin_ub);
    P.null_frac = env_param("NULL_FRAC", P.null_frac);
    MinimizerIndex idx;
    idx.build(ref, P.k, P.w, nthreads);
    LOG("index: %zu minimizers, B=%d", idx.entries.size(), idx.B);
    bool paired = man.files.size() >= 2;
    FastqReader r1, r2;
    r1.open(man.files[0], helper);
    if (paired) r2.open(man.files[1], helper);
    std::mutex in_mtx, out_mtx;
    const int BATCH = 4096;
    auto read_batch = [&](std::vector<Read>& a, std::vector<Read>& b, size_t n) {
        a.resize(n);
        b.resize(paired ? n : 0);
        size_t got = 0;
        for (; got < n; got++) {
            if (!r1.next(a[got])) break;
            if (paired && !r2.next(b[got])) {
                fprintf(stderr, "warning: second read file is shorter than the first\n");
                break;
            }
        }
        a.resize(got);
        if (paired) b.resize(got);
        return got;
    };
    InsertModel ins;
    QualModel qmod;
    // Estimate the insert size distribution from a first block of pairs.
    std::vector<Read> first1, first2;
    read_batch(first1, first2, paired ? 50000 : 0);
    if (paired && !first1.empty()) {
        std::vector<int> isz(first1.size(), -1);
        std::mutex wm;
        std::atomic<size_t> next(0);
        std::vector<double> qn(128, 0.0), qx(128, 0.0);
        QualModel qflat;
        auto work = [&]() {
            SRWorker w(ref, idx, P, ins, qflat);
            for (;;) {
                size_t i = next.fetch_add(64);
                if (i >= first1.size()) break;
                size_t e = std::min(first1.size(), i + 64);
                for (size_t j = i; j < e; j++) isz[j] = w.probe_pair(first1[j], first2[j]);
            }
            std::lock_guard<std::mutex> lk(wm);
            for (int q = 0; q < 128; q++) {
                qn[q] += w.qn[q];
                qx[q] += w.qx[q];
            }
        };
        std::vector<std::thread> th;
        for (int t = 0; t < nthreads; t++) th.emplace_back(work);
        for (auto& t : th) t.join();
        std::vector<int> v;
        for (int x : isz)
            if (x > 0) v.push_back(x);
        if (v.size() >= 50) {
            std::sort(v.begin(), v.end());
            double med = v[v.size() / 2];
            std::vector<double> dev;
            for (int x : v) dev.push_back(fabs(x - med));
            std::sort(dev.begin(), dev.end());
            double mad = dev[dev.size() / 2] * 1.4826;
            if (mad < 1) mad = 1;
            double s = 0, s2 = 0;
            size_t n = 0;
            for (int x : v)
                if (fabs(x - med) <= 5 * mad) {
                    s += x;
                    s2 += (double)x * x;
                    n++;
                }
            if (n >= 30) {
                double mean = s / n;
                double sd = sqrt(std::max(1.0, s2 / n - mean * mean));
                ins.mean = mean;
                ins.sd = std::max(sd, 10.0);
            }
        }
        LOG("insert size: %zu pairs, mean %.1f sd %.1f", v.size(), ins.mean, ins.sd);
        qmod.fit(qn, qx);
        std::string tab;
        for (int q = 0; q <= 41; q += 5) tab += " q" + std::to_string(q) + ":" + std::to_string(qmod.ma[q]) + "/" + std::to_string(qmod.mm[q]);
        LOG("quality scores (match/mismatch):%s", tab.c_str());
    }
    std::atomic<size_t> n_done(0);
    bool first_used = false;
    auto work = [&]() {
        SRWorker w(ref, idx, P, ins, qmod);
        std::vector<Read> a, b;
        OutBuf o;
        for (;;) {
            {
                std::lock_guard<std::mutex> lk(in_mtx);
                if (!first_used && !first1.empty()) {
                    // hand out the estimation block in slices
                    size_t n = std::min<size_t>(BATCH, first1.size());
                    a.assign(std::make_move_iterator(first1.end() - n), std::make_move_iterator(first1.end()));
                    first1.resize(first1.size() - n);
                    if (paired) {
                        b.assign(std::make_move_iterator(first2.end() - n), std::make_move_iterator(first2.end()));
                        first2.resize(first2.size() - n);
                    }
                    if (first1.empty()) first_used = true;
                } else {
                    first_used = true;
                    if (read_batch(a, b, BATCH) == 0) break;
                }
            }
            o.s.clear();
            for (size_t i = 0; i < a.size(); i++) {
                if (paired)
                    w.map_pair(a[i], b[i], o);
                else
                    w.map_single_end(a[i], o);
            }
            {
                std::lock_guard<std::mutex> lk(out_mtx);
                fwrite(o.s.data(), 1, o.s.size(), out);
            }
            n_done += a.size();
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nthreads; t++) th.emplace_back(work);
    for (auto& t : th) t.join();
    LOG("mapped %zu reads/pairs", (size_t)n_done);
}

int main(int argc, char** argv) {
    g_t0 = now_sec();
    init_nt4();
    if (argc < 6) {
        fprintf(stderr, "usage: mapper <ref.fa> <manifest.tsv> <out.sam> <threads> <gunzip.py>\n");
        return 1;
    }
    int nthreads = atoi(argv[4]);
    if (nthreads < 1) nthreads = 1;
    Manifest man = read_manifest(argv[2]);
    LOG("sample %s tech %s files %zu", man.sample.c_str(), man.tech.c_str(), man.files.size());
    Reference ref;
    ref.load(argv[1]);
    LOG("reference: %zu contigs, %u bases", ref.ctgs.size(), ref.total_len());
    FILE* out = fopen(argv[3], "wb");
    if (!out) die("cannot open output");
    static char obuf[1 << 24];
    setvbuf(out, obuf, _IOFBF, sizeof obuf);
    write_header(out, ref);
    std::string helper = argv[5];
    if (man.tech == "ont" || man.tech == "hifi" || man.tech == "pacbio" || man.tech == "nanopore")
        run_long(ref, man.files, man.tech, out, nthreads, helper);
    else
        run_short(ref, man, out, nthreads, helper);
    fclose(out);
    LOG("done");
    return 0;
}
