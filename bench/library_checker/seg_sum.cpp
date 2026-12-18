// Range Affine Range Sum with a hand-optimized lazy segment tree, given the
// same tricks as the LH tree so the comparison is fair:
//   - specialized (not generic), with pushes and tag math inlined;
//   - node sizes implied by level (no stored counts);
//   - leaves store only their value (no tag), internal nodes {sum, b, c};
//   - read-only query that walks one path down each side carrying the tag.
// Updates follow the AtCoder Library's iterative design.
#include "io.hpp"

static constexpr uint64_t MOD = 998244353;

struct SegSum {
    struct Inner { uint32_t sum, b, c; };   // c: pending tag x -> b*x + c for the children
    int n, log, size;
    std::vector<Inner> in;      // 1..size-1
    std::vector<uint32_t> leaf; // size

    static inline uint32_t mul(uint64_t x, uint64_t y) { return (uint32_t)(x * y % MOD); }
    static inline uint32_t aff(uint64_t a, uint64_t x, uint64_t b) { return (uint32_t)((a * x + b) % MOD); }
    static inline uint32_t affs(uint64_t a, uint64_t s, uint64_t b, uint64_t cnt) {
        return (uint32_t)((a * s + b * (cnt % MOD)) % MOD);
    }

    explicit SegSum(const std::vector<uint32_t> &a) : n((int)a.size()) {
        log = 0;
        while ((1 << log) < n) log++;
        if (log == 0) log = 1;
        size = 1 << log;
        in.assign(size, Inner{0, 1, 0});
        leaf.assign(size, 0);
        for (int i = 0; i < n; i++) leaf[i] = a[i];
        for (int k = size - 1; k >= 1; k--) pull(k);
    }
    size_t bytes() const { return in.size() * sizeof(Inner) + leaf.size() * sizeof(uint32_t); }

    inline uint32_t sumOf(int k) const { return k >= size ? leaf[k - size] : in[k].sum; }
    inline void pull(int k) { in[k].sum = (uint32_t)(((uint64_t)sumOf(2 * k) + sumOf(2 * k + 1)) % MOD); }
    // apply x -> b*x + c to node k of height h (span 2^h)
    inline void all_apply(int k, int h, uint64_t b, uint64_t c) {
        if (k >= size) { leaf[k - size] = aff(b, leaf[k - size], c); return; }
        Inner &x = in[k];
        x.sum = affs(b, x.sum, c, 1ull << h);
        x.b = mul(b, x.b); x.c = aff(b, x.c, c);
    }
    inline void push(int k, int h) {   // node k has height h >= 1
        Inner &x = in[k];
        if (x.b == 1 && x.c == 0) return;
        all_apply(2 * k, h - 1, x.b, x.c);
        all_apply(2 * k + 1, h - 1, x.b, x.c);
        x.b = 1; x.c = 0;
    }

    void apply(int l, int r, uint64_t b, uint64_t c) {   // [l, r)
        l += size; r += size;
        for (int t = log; t >= 1; t--) {
            if (((l >> t) << t) != l) push(l >> t, t);
            if (((r >> t) << t) != r) push((r - 1) >> t, t);
        }
        {
            int x = l, y = r, h = 0;
            while (x < y) {
                if (x & 1) all_apply(x++, h, b, c);
                if (y & 1) all_apply(--y, h, b, c);
                x >>= 1; y >>= 1; h++;
            }
        }
        for (int t = 1; t <= log; t++) {
            if (((l >> t) << t) != l) pull(l >> t);
            if (((r >> t) << t) != r) pull((r - 1) >> t);
        }
    }

    // Read-only walk query over [l, r), carrying the composed tag (ta, tb).
    uint32_t prod(int l, int r) const {
        int k = 1, lo = 0, hi = size, h = log;
        uint64_t ta = 1, tb = 0;
        auto whole = [&](int node, int height, uint64_t a, uint64_t b) -> uint64_t {
            return affs(a, sumOf(node), b, 1ull << height);
        };
        for (;;) {
            if (l == lo && r == hi) return (uint32_t)whole(k, h, ta, tb);
            int mid = (lo + hi) >> 1;
            if (r <= mid || l >= mid) {
                tb = aff(ta, in[k].c, tb); ta = mul(ta, in[k].b);
                if (r <= mid) { k = 2 * k; hi = mid; } else { k = 2 * k + 1; lo = mid; }
                h--;
            } else break;
        }
        tb = aff(ta, in[k].c, tb); ta = mul(ta, in[k].b);
        // split: [l, r) crosses the middle of node k
        uint64_t acc = 0;
        {   // [l, mid): suffix of child 2k
            int x = 2 * k, a = lo, hh = h - 1; uint64_t fa = ta, fb = tb;
            for (;;) {
                if (l == a) { acc += whole(x, hh, fa, fb); break; }
                fb = aff(fa, in[x].c, fb); fa = mul(fa, in[x].b);
                int m = a + (1 << (hh - 1));
                if (l <= m) {
                    acc += whole(2 * x + 1, hh - 1, fa, fb);
                    if (l == m) break;
                    x = 2 * x;
                } else { x = 2 * x + 1; a = m; }
                hh--;
            }
        }
        {   // [mid, r): prefix of child 2k+1
            int x = 2 * k + 1, b = hi, hh = h - 1; uint64_t fa = ta, fb = tb;
            for (;;) {
                if (r == b) { acc += whole(x, hh, fa, fb); break; }
                fb = aff(fa, in[x].c, fb); fa = mul(fa, in[x].b);
                int m = b - (1 << (hh - 1));
                if (r >= m) {
                    acc += whole(2 * x, hh - 1, fa, fb);
                    if (r == m) break;
                    x = 2 * x + 1;
                } else { x = 2 * x; b = m; }
                hh--;
            }
        }
        return (uint32_t)(acc % MOD);
    }
};

int main() {
    Input in; std::vector<uint32_t> a; std::vector<Query> qs;
    read_all(in, a, qs);
    Output out;
    Timer t;
    SegSum seg(a);
    for (const Query &q : qs) {
        if (q.t == 0) seg.apply(q.l, q.r, q.b, q.c);
        else out.u32(seg.prod(q.l, q.r));
    }
    fprintf(stderr, "ds_ms %.3f bytes %zu\n", t.ms(), seg.bytes());
}
