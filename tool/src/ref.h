// Reference genome: all contigs concatenated, one byte per base (0-3, 4 = N).
#pragma once
#include "util.h"

struct Contig {
    std::string name;
    uint32_t off;  // start in the concatenated sequence
    uint32_t len;
};

struct Reference {
    std::vector<Contig> ctgs;
    std::vector<uint8_t> seq;
    std::vector<uint32_t> starts;  // ctgs[i].off, for binary search

    void load(const char* path) {
        FILE* f = fopen(path, "rb");
        if (!f) die("cannot open reference");
        std::vector<char> buf(1 << 24);
        std::string name;
        bool in_name = false, have = false;
        uint64_t total = 0;
        seq.reserve(1 << 24);
        auto finish = [&]() {
            if (!have) return;
            Contig& c = ctgs.back();
            c.len = (uint32_t)(seq.size() - c.off);
        };
        bool line_start = true;
        size_t n;
        while ((n = fread(buf.data(), 1, buf.size(), f)) > 0) {
            for (size_t i = 0; i < n; i++) {
                char ch = buf[i];
                if (in_name) {
                    if (ch == '\n') {
                        in_name = false;
                        size_t sp = name.find_first_of(" \t\r");
                        if (sp != std::string::npos) name.resize(sp);
                        ctgs.push_back({name, (uint32_t)seq.size(), 0});
                        have = true;
                        line_start = true;
                    } else {
                        name.push_back(ch);
                    }
                    continue;
                }
                if (ch == '>' && line_start) {
                    finish();
                    in_name = true;
                    name.clear();
                    continue;
                }
                if (ch == '\n') {
                    line_start = true;
                    continue;
                }
                line_start = false;
                if (ch == '\r' || ch == ' ' || ch == '\t') continue;
                if (!have) continue;
                seq.push_back(g_nt4[(uint8_t)ch]);
            }
        }
        if (in_name) {
            size_t sp = name.find_first_of(" \t\r");
            if (sp != std::string::npos) name.resize(sp);
            ctgs.push_back({name, (uint32_t)seq.size(), 0});
            have = true;
        }
        finish();
        fclose(f);
        total = seq.size();
        if (total >= 0xF0000000ULL) die("reference too large (max ~4 Gb)");
        starts.clear();
        for (auto& c : ctgs) starts.push_back(c.off);
        // Padding so that unchecked reads slightly past the end stay in bounds.
        seq.resize(seq.size() + 1024, 4);
    }

    uint32_t total_len() const { return (uint32_t)(seq.size() - 1024); }

    // Contig index holding global position gpos.
    int contig_of(uint32_t gpos) const {
        int i = (int)(std::upper_bound(starts.begin(), starts.end(), gpos) - starts.begin()) - 1;
        return i < 0 ? 0 : i;
    }
};
