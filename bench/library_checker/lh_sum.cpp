// Range Affine Range Sum with the LH tree (sum version).
//
// Same algorithm as lh_tree.py, with sums instead of min/max. Records are
// stored in breadth-first (heap) order, level by level, keeping only nodes
// whose subtree reaches a real position. Each record holds the node's value v,
// its left and right tags (a*x + c), and the sum of each side subtree with
// that side's tag applied. A side of a node with lowest set bit L holds
// exactly L - 1 positions, so no counts are stored. Padding positions are
// never inside a fully covered side, so they never pick up a tag.
#include "io.hpp"

static constexpr uint64_t MOD = 998244353;

struct LHSum {
    struct Node { uint32_t al, bl, ar, br, v, sl, sr; };
    long n, N, root;
    int levels;
    std::vector<Node> D;
    std::vector<long> base;   // node with heap index k on level t is D[base[t] + k]
    std::vector<long> path;   // heap indices of visited nodes
    std::vector<int> plev;    // and their levels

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
        levels = K - 1;
        base.assign(levels, 0);
        std::vector<long> cnt(levels);
        long total = 0;
        for (int t = 0; t < levels; t++) {
            long L = 1L << (K - 1 - t);
            cnt[t] = std::min(1L << t, (n - 1) / (2 * L) + 1);   // node j's subtree starts at 2jL + 1
            base[t] = total - (1L << t);
            total += cnt[t];
        }
        D.assign(total, Node{1, 0, 1, 0, 0, 0, 0});
        path.assign(2 * K, 0); plev.assign(2 * K, 0);
        auto val = [&](long q) -> uint32_t { return q <= n ? a[q - 1] : 0; };  // q is 1-based
        for (int t = levels - 1; t >= 0; t--) {           // build bottom-up
            long L = 1L << (K - 1 - t);
            for (long j = 0; j < cnt[t]; j++) {
                long k = (1L << t) + j, q = (2 * j + 1) * L;
                Node &x = D[base[t] + k];
                x.v = val(q);
                if (L == 2) { x.sl = val(q - 1); x.sr = val(q + 1); continue; }
                auto total_of = [&](long kc) -> uint32_t {
                    if (kc - (1L << (t + 1)) >= cnt[t + 1]) return 0;   // unreachable: all padding
                    const Node &c = D[base[t + 1] + kc];
                    return (uint32_t)(((uint64_t)c.v + c.sl + c.sr) % MOD);
                };
                x.sl = total_of(2 * k);
                x.sr = total_of(2 * k + 1);
            }
        }
    }
    size_t bytes() const { return D.size() * sizeof(Node); }
    inline Node &at(long k, int t) { return D[base[t] + k]; }
    inline const Node &at(long k, int t) const { return D[base[t] + k]; }

    static inline void tagL(Node &p, uint64_t a, uint64_t b, long L) {
        p.al = mul(a, p.al); p.bl = aff(a, p.bl, b); p.sl = affs(a, p.sl, b, L - 1);
    }
    static inline void tagR(Node &p, uint64_t a, uint64_t b, long L) {
        p.ar = mul(a, p.ar); p.br = aff(a, p.br, b); p.sr = affs(a, p.sr, b, L - 1);
    }
    // Push a side tag (fa, fb) into child ch, whose lowest set bit is Lc.
    static inline void pushInto(Node &ch, uint64_t fa, uint64_t fb, long Lc) {
        ch.al = mul(fa, ch.al); ch.bl = aff(fa, ch.bl, fb);
        ch.ar = mul(fa, ch.ar); ch.br = aff(fa, ch.br, fb);
        ch.v = aff(fa, ch.v, fb);
        ch.sl = affs(fa, ch.sl, fb, Lc - 1);
        ch.sr = affs(fa, ch.sr, fb, Lc - 1);
    }
    inline void pushL(Node &p, long kc, int tc, long Lc) {
        if (p.al != 1 || p.bl != 0) { pushInto(at(kc, tc), p.al, p.bl, Lc); p.al = 1; p.bl = 0; }
    }
    inline void pushR(Node &p, long kc, int tc, long Lc) {
        if (p.ar != 1 || p.br != 0) { pushInto(at(kc, tc), p.ar, p.br, Lc); p.ar = 1; p.br = 0; }
    }

    // apply x -> a*x + b on positions i..j (inclusive, 0-based)
    void update(long i, long j, uint64_t a, uint64_t b) {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0, m = 0;
        for (;;) {
            path[m] = k; plev[m++] = t;
            Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) { tagL(s, a, b, L); goto fix; }
                pushL(s, 2 * k, t + 1, h); c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) { tagR(s, a, b, L); goto fix; }
                pushR(s, 2 * k + 1, t + 1, h); c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        {
            long h = L >> 1;
            Node &s = at(k, t);
            s.v = aff(a, s.v, b);
            if (l < c) {
                if (l == c - L + 1) tagL(s, a, b, L);
                else {
                    long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                    pushL(s, kd, td, Dd);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (l <= d) {
                            u.v = aff(a, u.v, b); tagR(u, a, b, Dd);
                            if (l == d) break;
                            pushL(u, 2 * kd, td + 1, H); d -= H; Dd = H; kd = 2 * kd; td++;
                        } else if (l == d + 1) { tagR(u, a, b, Dd); break; }
                        else { pushR(u, 2 * kd + 1, td + 1, H); d += H; Dd = H; kd = 2 * kd + 1; td++; }
                    }
                }
            }
            if (r > c) {
                Node &s2 = at(k, t);
                if (r == c + L - 1) tagR(s2, a, b, L);
                else {
                    long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                    pushR(s2, kd, td, Dd);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (r >= d) {
                            u.v = aff(a, u.v, b); tagL(u, a, b, Dd);
                            if (r == d) break;
                            pushR(u, 2 * kd + 1, td + 1, H); d += H; Dd = H; kd = 2 * kd + 1; td++;
                        } else if (r == d - 1) { tagL(u, a, b, Dd); break; }
                        else { pushL(u, 2 * kd, td + 1, H); d -= H; Dd = H; kd = 2 * kd; td++; }
                    }
                }
            }
        }
    fix:
        for (int q = m - 1; q > 0; q--) {
            long kk = path[q]; int tt = plev[q];
            const Node &u = at(kk, tt);
            uint32_t tot = (uint32_t)(((uint64_t)u.v + u.sl + u.sr) % MOD);
            Node &p = at(kk >> 1, tt - 1);
            if (kk & 1) p.sr = tot; else p.sl = tot;
        }
    }

    // sum of positions i..j (inclusive). Read-only: carries the tag (ta, tb) down.
    uint32_t sum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0;
        uint64_t ta = 1, tb = 0;
        for (;;) {
            const Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) return affs(ta, s.sl, tb, L - 1);
                tb = aff(ta, s.bl, tb); ta = mul(ta, s.al); c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) return affs(ta, s.sr, tb, L - 1);
                tb = aff(ta, s.br, tb); ta = mul(ta, s.ar); c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        const Node &s = at(k, t);
        long h = L >> 1;
        uint64_t acc = aff(ta, s.v, tb);
        if (l < c) {
            if (l == c - L + 1) acc += affs(ta, s.sl, tb, L - 1);
            else {
                uint64_t fa = mul(ta, s.al), fb = aff(ta, s.bl, tb);
                long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                for (;;) {
                    const Node &u = at(kd, td);
                    if (l <= d) {
                        acc += aff(fa, u.v, fb) + (uint64_t)affs(fa, u.sr, fb, Dd - 1);
                        if (l == d) break;
                        fb = aff(fa, u.bl, fb); fa = mul(fa, u.al); Dd >>= 1; d -= Dd; kd = 2 * kd; td++;
                    } else if (l == d + 1) { acc += affs(fa, u.sr, fb, Dd - 1); break; }
                    else { fb = aff(fa, u.br, fb); fa = mul(fa, u.ar); Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++; }
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) acc += affs(ta, s.sr, tb, L - 1);
            else {
                uint64_t fa = mul(ta, s.ar), fb = aff(ta, s.br, tb);
                long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                for (;;) {
                    const Node &u = at(kd, td);
                    if (r >= d) {
                        acc += aff(fa, u.v, fb) + (uint64_t)affs(fa, u.sl, fb, Dd - 1);
                        if (r == d) break;
                        fb = aff(fa, u.br, fb); fa = mul(fa, u.ar); Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++;
                    } else if (r == d - 1) { acc += affs(fa, u.sl, fb, Dd - 1); break; }
                    else { fb = aff(fa, u.bl, fb); fa = mul(fa, u.al); Dd >>= 1; d -= Dd; kd = 2 * kd; td++; }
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
