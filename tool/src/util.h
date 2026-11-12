// Shared helpers: timing, logging, nucleotide tables, hashing.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

static inline double now_sec() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}

extern double g_t0;
#define LOG(...)                                              \
    do {                                                      \
        fprintf(stderr, "[%8.2f] ", now_sec() - g_t0);        \
        fprintf(stderr, __VA_ARGS__);                         \
        fputc('\n', stderr);                                  \
    } while (0)

[[noreturn]] static inline void die(const char* msg) {
    fprintf(stderr, "error: %s\n", msg);
    exit(1);
}

// A=0 C=1 G=2 T=3, anything else 4.
extern uint8_t g_nt4[256];
static inline void init_nt4() {
    for (int i = 0; i < 256; i++) g_nt4[i] = 4;
    g_nt4['A'] = g_nt4['a'] = 0;
    g_nt4['C'] = g_nt4['c'] = 1;
    g_nt4['G'] = g_nt4['g'] = 2;
    g_nt4['T'] = g_nt4['t'] = 3;
    g_nt4['U'] = g_nt4['u'] = 3;
}

// Invertible 64-bit mixer (finalizer of a multiplicative hash); the salt keeps
// poly-A away from hash value 0.
static inline uint64_t mix64(uint64_t x) {
    x ^= 0x9E3779B97F4A7C15ULL;
    x ^= x >> 31;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 29;
    x *= 0x94D049BB133111EBULL;
    x ^= x >> 32;
    return x;
}

// Run fn(i) for i in [0, n) on nthreads threads with dynamic scheduling.
template <class F>
static void parallel_for(int64_t n, int nthreads, F&& fn) {
    std::atomic<int64_t> next(0);
    auto work = [&]() {
        for (;;) {
            int64_t i = next.fetch_add(1);
            if (i >= n) break;
            fn(i);
        }
    };
    std::vector<std::thread> th;
    int nt = (int)std::min<int64_t>(nthreads, std::max<int64_t>(n, 1));
    for (int t = 1; t < nt; t++) th.emplace_back(work);
    work();
    for (auto& t : th) t.join();
}

// Development override of a numeric parameter from the environment (MAPPER_<name>).
static inline double env_param(const char* name, double def) {
    std::string key = std::string("MAPPER_") + name;
    const char* v = getenv(key.c_str());
    return v ? atof(v) : def;
}

// Growable output buffer for SAM text.
struct OutBuf {
    std::string s;
    void put(const char* p, size_t n) { s.append(p, n); }
    void put(const std::string& x) { s.append(x); }
    void putc(char c) { s.push_back(c); }
    void put_int(int64_t v) {
        char b[24];
        int n = 0;
        bool neg = v < 0;
        uint64_t u = neg ? (uint64_t)(-v) : (uint64_t)v;
        do {
            b[n++] = (char)('0' + u % 10);
            u /= 10;
        } while (u);
        if (neg) s.push_back('-');
        while (n) s.push_back(b[--n]);
    }
};
