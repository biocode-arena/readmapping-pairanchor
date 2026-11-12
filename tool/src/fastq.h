// FASTQ reading from a decompressing child process (python3 gunzip.py file).
#pragma once
#include "util.h"

struct Read {
    std::string name;  // without a /1 or /2 suffix
    std::string seq;   // as given (upper-cased)
    std::string qual;
};

class LineReader {
   public:
    explicit LineReader(FILE* f) : f_(f), buf_(1 << 22), beg_(0), end_(0), eof_(false) {}
    // Next line without the newline; false at end of input.
    bool getline(std::string& line) {
        line.clear();
        for (;;) {
            if (beg_ == end_) {
                if (eof_ || !fill()) return !line.empty();
            }
            char* s = buf_.data() + beg_;
            char* nl = (char*)memchr(s, '\n', end_ - beg_);
            if (nl) {
                line.append(s, nl - s);
                beg_ = (nl - buf_.data()) + 1;
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            }
            line.append(s, end_ - beg_);
            beg_ = end_;
        }
    }

   private:
    bool fill() {
        size_t n = fread(buf_.data(), 1, buf_.size(), f_);
        beg_ = 0;
        end_ = n;
        if (n == 0) {
            eof_ = true;
            return false;
        }
        return true;
    }
    FILE* f_;
    std::vector<char> buf_;
    size_t beg_, end_;
    bool eof_;
};

class FastqReader {
   public:
    FastqReader() {}
    void open(const std::string& path, const std::string& helper) {
        const char* py = getenv("MAPPER_PYTHON");
        std::string cmd = std::string(py && *py ? py : "python3") + " '" + helper + "' '" + path + "'";
        f_ = popen(cmd.c_str(), "r");
        if (!f_) die("cannot start decompressor");
        lr_ = new LineReader(f_);
    }
    ~FastqReader() {
        if (f_) pclose(f_);
        delete lr_;
    }
    bool next(Read& r) {
        std::string& l = tmp_;
        do {
            if (!lr_->getline(l)) return false;
        } while (l.empty());
        if (l[0] != '@') {
            fprintf(stderr, "warning: malformed FASTQ record, stopping input here\n");
            return false;
        }
        size_t sp = l.find_first_of(" \t");
        r.name.assign(l, 1, (sp == std::string::npos ? l.size() : sp) - 1);
        size_t n = r.name.size();
        if (n >= 2 && r.name[n - 2] == '/' && (r.name[n - 1] == '1' || r.name[n - 1] == '2')) r.name.resize(n - 2);
        if (!lr_->getline(r.seq) || !lr_->getline(l) || !lr_->getline(r.qual)) {
            fprintf(stderr, "warning: truncated FASTQ record, stopping input here\n");
            return false;
        }
        for (auto& c : r.seq) c = (char)toupper((unsigned char)c);
        if (r.qual.size() != r.seq.size()) r.qual.assign(r.seq.size(), 'I');
        return true;
    }

   private:
    FILE* f_ = nullptr;
    LineReader* lr_ = nullptr;
    std::string tmp_;
};
