// Shared fast input/output for both solutions, so I/O cannot bias the comparison.
// Each solution times only its data-structure work and prints that to stderr.
#pragma once
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

struct Input {
    std::vector<char> buf;
    size_t p = 0;
    Input() {
        size_t cap = 1 << 16, len = 0;
        buf.resize(cap);
        size_t r;
        while ((r = fread(buf.data() + len, 1, cap - len, stdin)) > 0) {
            len += r;
            if (len == cap) { cap *= 2; buf.resize(cap); }
        }
        buf.resize(len + 1);
        buf[len] = 0;
    }
    uint32_t u32() {
        while (buf[p] < '0') p++;
        uint32_t x = 0;
        while (buf[p] >= '0') x = x * 10 + (buf[p++] - '0');
        return x;
    }
};

struct Output {
    std::vector<char> buf;
    void u32(uint32_t x) {
        char t[12]; int k = 0;
        do { t[k++] = char('0' + x % 10); x /= 10; } while (x);
        while (k) buf.push_back(t[--k]);
        buf.push_back('\n');
    }
    ~Output() { fwrite(buf.data(), 1, buf.size(), stdout); }
};

struct Query { uint32_t t, l, r, b, c; };

// Reads the whole input first, so the timed part is pure data-structure work.
inline void read_all(Input &in, std::vector<uint32_t> &a, std::vector<Query> &qs) {
    uint32_t n = in.u32(), q = in.u32();
    a.resize(n);
    for (auto &x : a) x = in.u32();
    qs.resize(q);
    for (auto &x : qs) {
        x.t = in.u32(); x.l = in.u32(); x.r = in.u32();
        if (x.t == 0) { x.b = in.u32(); x.c = in.u32(); }
    }
}

struct Timer {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double ms() const {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    }
};
