// Range Affine Range Sum with the LH tree (sum version).
//
// Same layout as lh_tree.py, with sums instead of min/max:
// node q (even, 1-based position q) has record q >> 1 holding its value v,
// its left and right tags (a*x + c), and the sum of each side subtree with
// that side's tag applied. A side of a node with lowest set bit L holds
// exactly L - 1 positions, so no counts are stored. Padding positions are
// never inside a fully covered side, so they never pick up a tag.
#include "io.hpp"

static constexpr uint64_t MOD = 998244353;

struct LHSum {
    struct Node { uint32_t al, bl, ar, br, v, sl, sr; };
    long n, N, root;
    std::vector<Node> D;
    std::vector<long> path;

    static inline uint32_t mul(uint64_t x, uint64_t y) { return (uint32_t)(x * y % MOD); }
    static inline uint32_t aff(uint64_t a, uint64_t x, uint64_t b) { return (uint32_t)((a * x + b) % MOD); }
    // a * sum + b * cnt
    static inline uint32_t affs(uint64_t a, uint64_t s, uint64_t b, uint64_t cnt) {
        return (uint32_t)((a * s + b * (cnt % MOD)) % MOD);
    }

    explicit LHSum(const std::vector<uint32_t> &a) : n((long)a.size()) {
        int K = 2;
        while ((1L << K) - 1 < n) K++;
        N = (1L << K) - 1;
        root = (N + 1) >> 1;
        long c = root, L = root, top = root;
        while (L > 2) { L >>= 1; c = c < n ? c + L : c - L; if (c > top) top = c; }
        D.assign((top >> 1) + 1, Node{1, 0, 1, 0, 0, 0, 0});
        path.assign(2 * K, 0);
        auto val = [&](long q) -> uint32_t { return q <= n ? a[q - 1] : 0; };  // q is 1-based
        // Build bottom-up by height: lowest set bit 2, then 4, ...
        for (long Lb = 2; Lb <= root; Lb <<= 1) {
            for (long q = Lb; q <= top; q += 2 * Lb) {
                Node &x = D[q >> 1];
                x.v = val(q);
                if (Lb == 2) { x.sl = val(q - 1); x.sr = val(q + 1); }
                else {
                    long h = Lb >> 1;
                    const Node &lc = D[(q - h) >> 1];
                    x.sl = (uint32_t)(((uint64_t)lc.v + lc.sl + lc.sr) % MOD);
                    if (((q + h) >> 1) < (long)D.size()) {
                        const Node &rc = D[(q + h) >> 1];
                        x.sr = (uint32_t)(((uint64_t)rc.v + rc.sl + rc.sr) % MOD);
                    } else x.sr = 0;   // right subtree is all padding
                }
            }
        }
    }
    size_t bytes() const { return D.size() * sizeof(Node); }

    static inline void tagL(Node &p, uint64_t a, uint64_t b, long L) {
        p.al = mul(a, p.al); p.bl = aff(a, p.bl, b); p.sl = affs(a, p.sl, b, L - 1);
    }
    static inline void tagR(Node &p, uint64_t a, uint64_t b, long L) {
        p.ar = mul(a, p.ar); p.br = aff(a, p.br, b); p.sr = affs(a, p.sr, b, L - 1);
    }
    // Push parent's side tag (fa, fb) into child ch, whose lowest set bit is Lc.
    static inline void pushInto(Node &ch, uint64_t fa, uint64_t fb, long Lc) {
        ch.al = mul(fa, ch.al); ch.bl = aff(fa, ch.bl, fb);
        ch.ar = mul(fa, ch.ar); ch.br = aff(fa, ch.br, fb);
        ch.v = aff(fa, ch.v, fb);
        ch.sl = affs(fa, ch.sl, fb, Lc - 1);
        ch.sr = affs(fa, ch.sr, fb, Lc - 1);
    }
    inline void pushL(Node &p, long child, long Lc) {
        if (p.al != 1 || p.bl != 0) { pushInto(D[child >> 1], p.al, p.bl, Lc); p.al = 1; p.bl = 0; }
    }
    inline void pushR(Node &p, long child, long Lc) {
        if (p.ar != 1 || p.br != 0) { pushInto(D[child >> 1], p.ar, p.br, Lc); p.ar = 1; p.br = 0; }
    }

    // apply x -> a*x + b on positions i..j (inclusive, 0-based)
    void update(long i, long j, uint64_t a, uint64_t b) {
        long l = i + 1, r = j + 1, c = root, L = root;
        int m = 0;
        for (;;) {
            path[m++] = c;
            Node &s = D[c >> 1];
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) { tagL(s, a, b, L); goto fix; }
                pushL(s, c - h, h); c -= h; L = h;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) { tagR(s, a, b, L); goto fix; }
                pushR(s, c + h, h); c += h; L = h;
            } else break;
        }
        {
            long h = L >> 1;
            D[c >> 1].v = aff(a, D[c >> 1].v, b);
            if (l < c) {
                Node &s = D[c >> 1];
                if (l == c - L + 1) tagL(s, a, b, L);
                else {
                    long d = c - h, Dd = h;
                    pushL(s, d, Dd);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        long H = Dd >> 1;
                        if (l <= d) {
                            t.v = aff(a, t.v, b); tagR(t, a, b, Dd);
                            if (l == d) break;
                            pushL(t, d - H, H); d -= H; Dd = H;
                        } else if (l == d + 1) { tagR(t, a, b, Dd); break; }
                        else { pushR(t, d + H, H); d += H; Dd = H; }
                    }
                }
            }
            if (r > c) {
                Node &s = D[c >> 1];
                if (r == c + L - 1) tagR(s, a, b, L);
                else {
                    long d = c + h, Dd = h;
                    pushR(s, d, Dd);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        long H = Dd >> 1;
                        if (r >= d) {
                            t.v = aff(a, t.v, b); tagL(t, a, b, Dd);
                            if (r == d) break;
                            pushR(t, d + H, H); d += H; Dd = H;
                        } else if (r == d - 1) { tagL(t, a, b, Dd); break; }
                        else { pushL(t, d - H, H); d -= H; Dd = H; }
                    }
                }
            }
        }
    fix:
        for (int k = m - 1; k > 0; k--) {
            long q = path[k];
            const Node &t = D[q >> 1];
            uint32_t tot = (uint32_t)(((uint64_t)t.v + t.sl + t.sr) % MOD);
            long L2 = q & -q;
            if (q & (L2 << 1)) D[(q - L2) >> 1].sr = tot;
            else               D[(q + L2) >> 1].sl = tot;
        }
    }

    // sum of positions i..j (inclusive). Read-only: carries the tag (ta, tb) down.
    uint32_t sum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root;
        uint64_t ta = 1, tb = 0;
        for (;;) {
            const Node &s = D[c >> 1];
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) return affs(ta, s.sl, tb, L - 1);
                tb = aff(ta, s.bl, tb); ta = mul(ta, s.al); c -= h; L = h;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) return affs(ta, s.sr, tb, L - 1);
                tb = aff(ta, s.br, tb); ta = mul(ta, s.ar); c += h; L = h;
            } else break;
        }
        const Node &s = D[c >> 1];
        long h = L >> 1;
        uint64_t acc = aff(ta, s.v, tb);
        if (l < c) {
            if (l == c - L + 1) acc += affs(ta, s.sl, tb, L - 1);
            else {
                uint64_t fa = mul(ta, s.al), fb = aff(ta, s.bl, tb);
                long d = c - h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    if (l <= d) {
                        acc += aff(fa, t.v, fb) + (uint64_t)affs(fa, t.sr, fb, Dd - 1);
                        if (l == d) break;
                        fb = aff(fa, t.bl, fb); fa = mul(fa, t.al); Dd >>= 1; d -= Dd;
                    } else if (l == d + 1) { acc += affs(fa, t.sr, fb, Dd - 1); break; }
                    else { fb = aff(fa, t.br, fb); fa = mul(fa, t.ar); Dd >>= 1; d += Dd; }
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) acc += affs(ta, s.sr, tb, L - 1);
            else {
                uint64_t fa = mul(ta, s.ar), fb = aff(ta, s.br, tb);
                long d = c + h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    if (r >= d) {
                        acc += aff(fa, t.v, fb) + (uint64_t)affs(fa, t.sl, fb, Dd - 1);
                        if (r == d) break;
                        fb = aff(fa, t.br, fb); fa = mul(fa, t.ar); Dd >>= 1; d += Dd;
                    } else if (r == d - 1) { acc += affs(fa, t.sl, fb, Dd - 1); break; }
                    else { fb = aff(fa, t.bl, fb); fa = mul(fa, t.al); Dd >>= 1; d -= Dd; }
                }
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
    LHSum lh(a);
    for (const Query &q : qs) {
        if (q.t == 0) lh.update(q.l, q.r - 1, q.b, q.c);
        else out.u32(lh.sum(q.l, q.r - 1));
    }
    fprintf(stderr, "ds_ms %.3f bytes %zu\n", t.ms(), lh.bytes());
}
