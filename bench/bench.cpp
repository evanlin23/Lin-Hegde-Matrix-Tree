// Head-to-head benchmark: LH tree vs. lazy segment tree, both in C++.
//
// Both structures support shift(i, j, d), scale(i, j, a), minimum(i, j) on
// doubles, ranges inclusive. Both use flat arrays, loops instead of recursion,
// and the same tag representation (x -> a*x + b).
//
//   SegTree: AtCoder Library lazy segment tree design. 2s node records
//            {mn, mx} plus s lazy records {a, b}, s = power of two >= n.
//   LHTree:  the LH tree from lh_tree.py. One 9-double record per node,
//            stored in in-order position, only up to the largest reachable node.
//   LHTreeE: the same algorithm with records in breadth-first (heap) order,
//            level by level. Faster for large n; this is the recommended layout.
//   LHTreeC, LHTreeBL: experiments (compact bottom level; branch-free walks).
//            Both are slower; kept so the results can be reproduced.
//
// Build:  g++ -O2 -std=c++17 -o bench/bench bench/bench.cpp
// Run:    bench/bench            (checks correctness first, then times)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <cstring>

using namespace std;

// ---------------------------------------------------------- branch-free helpers --
// sel(c, x, y) = c ? x : y, done with bit masks so it never branches and is exact.
static inline double sel(bool c, double x, double y) {
    uint64_t m = -(uint64_t)c, xi, yi;
    memcpy(&xi, &x, 8); memcpy(&yi, &y, 8);
    uint64_t r = (xi & m) | (yi & ~m);
    double o; memcpy(&o, &r, 8); return o;
}
// Image of [lo, hi] under x -> a*x + b. The map is monotone, so the image is
// [min, max] of the two endpoint images: no branch on the sign of a.
static inline void map_mm(double a, double b, double &lo, double &hi) {
    double x = a * lo + b, y = a * hi + b;
    lo = x < y ? x : y;   // minsd / maxsd
    hi = x < y ? y : x;
}

// ---------------------------------------------------------------- SegTree --
struct SegTree {
    struct S { double mn, mx; };
    struct F { double a, b; };
    int n, log, size;
    vector<S> d;
    vector<F> lz;

    explicit SegTree(int n_) : n(n_) {
        log = 0;
        while ((1 << log) < n) log++;
        if (log == 0) log = 1;
        size = 1 << log;
        d.assign(2 * size, S{0, 0});
        lz.assign(size, F{1, 0});
    }
    size_t bytes() const { return d.size() * sizeof(S) + lz.size() * sizeof(F); }

    inline void all_apply(int k, double a, double b) {
        S &s = d[k];
        if (a >= 0) { s.mn = a * s.mn + b; s.mx = a * s.mx + b; }
        else { double x = s.mn; s.mn = a * s.mx + b; s.mx = a * x + b; }
        if (k < size) { F &f = lz[k]; f.b = a * f.b + b; f.a *= a; }
    }
    inline void push(int k) {
        F f = lz[k];
        if (f.a == 1 && f.b == 0) return;
        all_apply(2 * k, f.a, f.b);
        all_apply(2 * k + 1, f.a, f.b);
        lz[k] = F{1, 0};
    }
    inline void pull(int k) {
        const S &x = d[2 * k], &y = d[2 * k + 1];
        d[k] = S{min(x.mn, y.mn), max(x.mx, y.mx)};
    }
    void apply(int i, int j, double a, double b) {
        int l = i + size, r = j + 1 + size;
        for (int t = log; t >= 1; t--) {
            if (((l >> t) << t) != l) push(l >> t);
            if (((r >> t) << t) != r) push((r - 1) >> t);
        }
        int l2 = l, r2 = r;
        while (l < r) {
            if (l & 1) all_apply(l++, a, b);
            if (r & 1) all_apply(--r, a, b);
            l >>= 1; r >>= 1;
        }
        l = l2; r = r2;
        for (int t = 1; t <= log; t++) {
            if (((l >> t) << t) != l) pull(l >> t);
            if (((r >> t) << t) != r) pull((r - 1) >> t);
        }
    }
    void shift(int i, int j, double x) { apply(i, j, 1, x); }
    void scale(int i, int j, double x) { apply(i, j, x, 0); }
    // Read-only top-down query that carries the composed tag (t_a, t_b), like
    // the LH tree's query. Used when read_only_query is set.
    bool read_only_query = false;
    double query_ro(int k, int lo, int hi, int l, int r, double ta, double tb) const {
        if (l <= lo && hi <= r) return ta * (ta >= 0 ? d[k].mn : d[k].mx) + tb;
        double na = ta * lz[k].a, nb = ta * lz[k].b + tb;
        int mid = (lo + hi) >> 1;
        double best = INFINITY;
        if (l < mid) best = query_ro(2 * k, lo, mid, l, r, na, nb);
        if (r > mid) best = min(best, query_ro(2 * k + 1, mid, hi, l, r, na, nb));
        return best;
    }
    // Read-only, loop-based query in the LH tree's style: descend to the node
    // where [l, r) splits, then walk one path down each side, carrying the tag.
    bool walk_query = false;
    inline double summary(int k, double ta, double tb) const {
        return ta * (ta >= 0 ? d[k].mn : d[k].mx) + tb;
    }
    double query_walk(int l, int r) const {
        int k = 1, lo = 0, hi = size;
        double ta = 1, tb = 0;
        for (;;) {
            if (l == lo && r == hi) return summary(k, ta, tb);
            int mid = (lo + hi) >> 1;
            if (r <= mid || l >= mid) {
                tb = ta * lz[k].b + tb; ta *= lz[k].a;
                if (r <= mid) { k = 2 * k; hi = mid; } else { k = 2 * k + 1; lo = mid; }
            } else break;
        }
        tb = ta * lz[k].b + tb; ta *= lz[k].a;       // tag above both children
        int mid = (lo + hi) >> 1;
        double best = INFINITY;
        {   // left part [l, mid): a suffix of child 2k
            int x = 2 * k, a = lo, b = mid; double fa = ta, fb = tb;
            for (;;) {
                if (l == a) { best = min(best, summary(x, fa, fb)); break; }
                fb = fa * lz[x].b + fb; fa *= lz[x].a;
                int m = (a + b) >> 1;
                if (l <= m) {
                    best = min(best, summary(2 * x + 1, fa, fb));
                    if (l == m) break;
                    x = 2 * x; b = m;
                } else { x = 2 * x + 1; a = m; }
            }
        }
        {   // right part [mid, r): a prefix of child 2k+1
            int x = 2 * k + 1, a = mid, b = hi; double fa = ta, fb = tb;
            for (;;) {
                if (r == b) { best = min(best, summary(x, fa, fb)); break; }
                fb = fa * lz[x].b + fb; fa *= lz[x].a;
                int m = (a + b) >> 1;
                if (r >= m) {
                    best = min(best, summary(2 * x, fa, fb));
                    if (r == m) break;
                    x = 2 * x + 1; a = m;
                } else { x = 2 * x; b = m; }
            }
        }
        return best;
    }
    double minimum(int i, int j) {
        if (walk_query) return query_walk(i, j + 1);
        if (read_only_query) return query_ro(1, 0, size, i, j + 1, 1, 0);
        int l = i + size, r = j + 1 + size;
        for (int t = log; t >= 1; t--) {
            if (((l >> t) << t) != l) push(l >> t);
            if (((r >> t) << t) != r) push((r - 1) >> t);
        }
        double best = INFINITY;
        while (l < r) {
            if (l & 1) best = min(best, d[l++].mn);
            if (r & 1) best = min(best, d[--r].mn);
            l >>= 1; r >>= 1;
        }
        return best;
    }
};

// ------------------------------------------------------------ SegTreeFold --
// Lazy segment tree with the LH tree's bottom-level trick: leaves are blocks
// of two values with no tag and no stored min/max, so the tree is one level
// shorter. Updates push top-down to the two end blocks, tag whole nodes/blocks
// AtCoder-style, update partial end positions directly, then pull. Queries are
// read-only and carry the tag down.
struct SegTreeFold {
    struct S { double mn, mx; };
    struct F { double a, b; };
    struct B { double v0, v1; };
    int n, m, log, size;
    vector<S> d;    // internal nodes 1..size-1
    vector<F> lz;   // internal nodes 1..size-1
    vector<B> leaf; // block k = positions 2k, 2k+1

    explicit SegTreeFold(int n_) : n(n_) {
        m = (n + 1) / 2;
        log = 0;
        while ((1 << log) < m) log++;
        if (log == 0) log = 1;
        size = 1 << log;
        d.assign(size, S{0, 0});
        lz.assign(size, F{1, 0});
        leaf.assign(size, B{0, 0});
    }
    size_t bytes() const { return d.size() * sizeof(S) + lz.size() * sizeof(F) + leaf.size() * sizeof(B); }

    inline S get(int k) const {          // summary of node k (k >= size: a leaf block)
        if (k < size) return d[k];
        const B &b = leaf[k - size];
        return S{min(b.v0, b.v1), max(b.v0, b.v1)};
    }
    inline void all_apply(int k, double a, double b) {
        if (k >= size) { B &x = leaf[k - size]; x.v0 = a * x.v0 + b; x.v1 = a * x.v1 + b; return; }
        S &s = d[k];
        if (a >= 0) { s.mn = a * s.mn + b; s.mx = a * s.mx + b; }
        else { double x = s.mn; s.mn = a * s.mx + b; s.mx = a * x + b; }
        F &f = lz[k]; f.b = a * f.b + b; f.a *= a;
    }
    inline void push(int k) {
        F f = lz[k];
        if (f.a == 1 && f.b == 0) return;
        all_apply(2 * k, f.a, f.b);
        all_apply(2 * k + 1, f.a, f.b);
        lz[k] = F{1, 0};
    }
    inline void pull(int k) {
        S x = get(2 * k), y = get(2 * k + 1);
        d[k] = S{min(x.mn, y.mn), max(x.mx, y.mx)};
    }
    void apply(int i, int j, double a, double b) {
        int l = ((i + 1) >> 1) + size, r = ((j + 1) >> 1) + size;   // whole blocks [l, r)
        int bi = (i >> 1) + size, bj = (j >> 1) + size;             // end blocks
        bool pi = i & 1, pj = !(j & 1);                             // end block only partly covered?
        // Push top-down over every node that is partly covered (AtCoder rule for
        // [l, r), plus the ancestors of a partly covered end block).
        for (int t = log; t >= 1; t--) {
            if (l < r) {
                if (((l >> t) << t) != l) push(l >> t);
                if (((r >> t) << t) != r) push((r - 1) >> t);
            }
            if (pi) push(bi >> t);
            if (pj) push(bj >> t);
        }
        for (int x = l, y = r; x < y; x >>= 1, y >>= 1) {
            if (x & 1) all_apply(x++, a, b);
            if (y & 1) all_apply(--y, a, b);
        }
        if (pi) { double &v = leaf[bi - size].v1; v = a * v + b; }
        if (pj) { double &v = leaf[bj - size].v0; v = a * v + b; }
        // Pull bottom-up over the same partly covered nodes (never a tagged one).
        for (int t = 1; t <= log; t++) {
            if (l < r) {
                if (((l >> t) << t) != l) pull(l >> t);
                if (((r >> t) << t) != r) pull((r - 1) >> t);
            }
            if (pi) pull(bi >> t);
            if (pj) pull(bj >> t);
        }
    }
    void shift(int i, int j, double x) { apply(i, j, 1, x); }
    void scale(int i, int j, double x) { apply(i, j, x, 0); }

    // node k covers positions [lo, hi)
    double query(int k, int lo, int hi, int l, int r, double ta, double tb) const {
        if (l <= lo && hi <= r) { S s = get(k); return ta * (ta >= 0 ? s.mn : s.mx) + tb; }
        if (k >= size) {                                   // part of a leaf block: one value
            const B &x = leaf[k - size];
            return ta * (l <= lo ? x.v0 : x.v1) + tb;
        }
        double na = ta * lz[k].a, nb = ta * lz[k].b + tb;
        int mid = (lo + hi) >> 1;
        double best = INFINITY;
        if (l < mid) best = query(2 * k, lo, mid, l, r, na, nb);
        if (r > mid) best = min(best, query(2 * k + 1, mid, hi, l, r, na, nb));
        return best;
    }
    double minimum(int i, int j) const { return query(1, 0, 2 * size, i, j + 1, 1, 0); }
};

// ----------------------------------------------------------------- LHTree --
struct LHTree {
    // Node q (even, 1-based position q) has record q >> 1.
    struct Node { double al, bl, ar, br, v, ll, lh, rl, rh; };
    long n, N, root;
    vector<Node> D;
    vector<long> path;

    explicit LHTree(long n_) : n(n_) {
        int K = 2;
        while ((1L << K) - 1 < n) K++;
        N = (1L << K) - 1;
        root = (N + 1) >> 1;
        long c = root, L = root, top = root;   // largest node that can be reached
        while (L > 2) { L >>= 1; c = c < n ? c + L : c - L; top = max(top, c); }
        D.assign((top >> 1) + 1, Node{1, 0, 1, 0, 0, 0, 0, 0, 0});
        path.assign(2 * K, 0);
    }
    size_t bytes() const { return D.size() * sizeof(Node); }

    static inline void map(double a, double b, double &lo, double &hi) {
#ifdef LH_MINMAX
        map_mm(a, b, lo, hi); return;
#endif
        if (a >= 0) { lo = a * lo + b; hi = a * hi + b; }
        else { double x = lo; lo = a * hi + b; hi = a * x + b; }
    }
    static inline void tagL(Node &p, double a, double b) {
        p.al *= a; p.bl = a * p.bl + b; map(a, b, p.ll, p.lh);
    }
    static inline void tagR(Node &p, double a, double b) {
        p.ar *= a; p.br = a * p.br + b; map(a, b, p.rl, p.rh);
    }
    static inline void pushInto(Node &ch, double fa, double fb) {
        ch.al *= fa; ch.bl = fa * ch.bl + fb;
        ch.ar *= fa; ch.br = fa * ch.br + fb;
        ch.v = fa * ch.v + fb;
        map(fa, fb, ch.ll, ch.lh);
        map(fa, fb, ch.rl, ch.rh);
    }
    inline void pushL(Node &p, long child) {
        if (p.al != 1 || p.bl != 0) { pushInto(D[child >> 1], p.al, p.bl); p.al = 1; p.bl = 0; }
    }
    inline void pushR(Node &p, long child) {
        if (p.ar != 1 || p.br != 0) { pushInto(D[child >> 1], p.ar, p.br); p.ar = 1; p.br = 0; }
    }

    void update(long i, long j, double a, double b) {
        long l = i + 1, r = j + 1, c = root, L = root;
        int m = 0;
        for (;;) {
            path[m++] = c;
            Node &s = D[c >> 1];
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) { tagL(s, a, b); goto fix; }
                pushL(s, c - h); c -= h; L = h;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) { tagR(s, a, b); goto fix; }
                pushR(s, c + h); c += h; L = h;
            } else break;
        }
        {   // split node c
            Node &s = D[c >> 1];
            long h = L >> 1;
            s.v = a * s.v + b;
            if (l < c) {                                   // suffix walk on the left
                if (l == c - L + 1) tagL(s, a, b);
                else {
                    long d = c - h, Dd = h;
                    pushL(s, d);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        long H = Dd >> 1;
                        if (l <= d) {
                            t.v = a * t.v + b; tagR(t, a, b);
                            if (l == d) break;
                            pushL(t, d - H); d -= H; Dd = H;
                        } else if (l == d + 1) { tagR(t, a, b); break; }
                        else { pushR(t, d + H); d += H; Dd = H; }
                    }
                }
            }
            Node &s2 = D[c >> 1];
            if (r > c) {                                   // prefix walk on the right
                if (r == c + L - 1) tagR(s2, a, b);
                else {
                    long d = c + h, Dd = h;
                    pushR(s2, d);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        long H = Dd >> 1;
                        if (r >= d) {
                            t.v = a * t.v + b; tagL(t, a, b);
                            if (r == d) break;
                            pushR(t, d + H); d += H; Dd = H;
                        } else if (r == d - 1) { tagL(t, a, b); break; }
                        else { pushL(t, d - H); d -= H; Dd = H; }
                    }
                }
            }
        }
    fix:
        for (int k = m - 1; k > 0; k--) {
            long q = path[k];
            const Node &t = D[q >> 1];
            double lo = min(t.v, min(t.ll, t.rl)), hi = max(t.v, max(t.lh, t.rh));
            long L2 = q & -q;
            if (q & (L2 << 1)) { Node &p = D[(q - L2) >> 1]; p.rl = lo; p.rh = hi; }
            else               { Node &p = D[(q + L2) >> 1]; p.ll = lo; p.lh = hi; }
        }
    }
    void shift(long i, long j, double x) { update(i, j, 1, x); }
    void scale(long i, long j, double x) { update(i, j, x, 0); }

    static inline double sideMin(double ta, double tb, double lo, double hi) {
        return ta * (ta >= 0 ? lo : hi) + tb;
    }
    double minimum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root;
        double ta = 1, tb = 0;
        for (;;) {
            const Node &s = D[c >> 1];
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) return sideMin(ta, tb, s.ll, s.lh);
                tb = ta * s.bl + tb; ta *= s.al; c -= h; L = h;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) return sideMin(ta, tb, s.rl, s.rh);
                tb = ta * s.br + tb; ta *= s.ar; c += h; L = h;
            } else break;
        }
        const Node &s = D[c >> 1];
        long h = L >> 1;
        double best = ta * s.v + tb;
        if (l < c) {
            if (l == c - L + 1) best = min(best, sideMin(ta, tb, s.ll, s.lh));
            else {
                double fa = ta * s.al, fb = ta * s.bl + tb;
                long d = c - h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    if (l <= d) {
                        best = min(best, fa * t.v + fb);
                        best = min(best, sideMin(fa, fb, t.rl, t.rh));
                        if (l == d) break;
                        fb = fa * t.bl + fb; fa *= t.al; Dd >>= 1; d -= Dd;
                    } else if (l == d + 1) { best = min(best, sideMin(fa, fb, t.rl, t.rh)); break; }
                    else { fb = fa * t.br + fb; fa *= t.ar; Dd >>= 1; d += Dd; }
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) best = min(best, sideMin(ta, tb, s.rl, s.rh));
            else {
                double fa = ta * s.ar, fb = ta * s.br + tb;
                long d = c + h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    if (r >= d) {
                        best = min(best, fa * t.v + fb);
                        best = min(best, sideMin(fa, fb, t.ll, t.lh));
                        if (r == d) break;
                        fb = fa * t.br + fb; fa *= t.ar; Dd >>= 1; d += Dd;
                    } else if (r == d - 1) { best = min(best, sideMin(fa, fb, t.ll, t.lh)); break; }
                    else { fb = fa * t.bl + fb; fa *= t.al; Dd >>= 1; d -= Dd; }
                }
            }
        }
        return best;
    }
};

// ---------------------------------------------------------------- LHTreeBL --
// The LH tree with branch-free walks: each step computes "covered?" and "which
// side?" as values, applies tags through sel() (identity when not covered),
// pushes unconditionally, and picks the side by array index. The only
// data-dependent branches left are loop exits (taken once per walk).
struct LHTreeBL {
    struct Node { double a[2], b[2], lo[2], hi[2], v; };   // [0] = left side, [1] = right
    long n, N, root;
    vector<Node> D;
    vector<long> path;

    explicit LHTreeBL(long n_) : n(n_) {
        int K = 2;
        while ((1L << K) - 1 < n) K++;
        N = (1L << K) - 1;
        root = (N + 1) >> 1;
        long c = root, L = root, top = root;
        while (L > 2) { L >>= 1; c = c < n ? c + L : c - L; top = max(top, c); }
        D.assign((top >> 1) + 1, Node{{1, 1}, {0, 0}, {0, 0}, {0, 0}, 0});
        path.assign(2 * K, 0);
    }
    size_t bytes() const { return D.size() * sizeof(Node); }

    static inline void tag(Node &p, int s, double a, double b) {
        p.a[s] *= a; p.b[s] = a * p.b[s] + b; map_mm(a, b, p.lo[s], p.hi[s]);
    }
    // Push p's tag on side s into child ch, unconditionally (identity is exact).
    static inline void push(Node &p, int s, Node &ch) {
        double fa = p.a[s], fb = p.b[s];
#ifdef BL_CONDPUSH
        if (fa == 1 && fb == 0) return;
#endif
        ch.a[0] *= fa; ch.b[0] = fa * ch.b[0] + fb;
        ch.a[1] *= fa; ch.b[1] = fa * ch.b[1] + fb;
        ch.v = fa * ch.v + fb;
        map_mm(fa, fb, ch.lo[0], ch.hi[0]);
        map_mm(fa, fb, ch.lo[1], ch.hi[1]);
        p.a[s] = 1; p.b[s] = 0;
    }

    void update(long i, long j, double a, double b) {
        long l = i + 1, r = j + 1, c = root, L = root;
        int m = 0;
        for (;;) {                                         // 1. descend to the split
            path[m++] = c;
            if (l <= c && c <= r) break;
            Node &s = D[c >> 1];
            long h = L >> 1;
            int side = r > c;                              // 0: left, 1: right
            long first = side ? c + 1 : c - L + 1, last = side ? c + L - 1 : c - 1;
            if (l == first && r == last) { tag(s, side, a, b); goto fix; }
            long child = side ? c + h : c - h;
            push(s, side, D[child >> 1]);
            c = child; L = h;
        }
        {
            Node &s = D[c >> 1];
            long h = L >> 1;
            s.v = a * s.v + b;                             // 2. split node
            if (l < c) {                                   // 3. suffix walk on the left
                if (l == c - L + 1) tag(s, 0, a, b);
                else {
                    long d = c - h, Dd = h;
                    push(s, 0, D[d >> 1]);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        bool self = l <= d, right = l <= d + 1;  // right side wholly covered?
                        t.v = sel(self, a, 1) * t.v + sel(self, b, 0);
                        tag(t, 1, sel(right, a, 1), sel(right, b, 0));
                        if (l == d || l == d + 1) break;
                        int side = l > d;                  // l < d: go left; l > d+1: go right
                        long H = Dd >> 1, child = side ? d + H : d - H;
                        push(t, side, D[child >> 1]);
                        d = child; Dd = H;
                    }
                }
            }
            if (r > c) {                                   // 4. prefix walk on the right
                Node &s2 = D[c >> 1];
                if (r == c + L - 1) tag(s2, 1, a, b);
                else {
                    long d = c + h, Dd = h;
                    push(s2, 1, D[d >> 1]);
                    for (;;) {
                        path[m++] = d;
                        Node &t = D[d >> 1];
                        bool self = r >= d, left = r >= d - 1;
                        t.v = sel(self, a, 1) * t.v + sel(self, b, 0);
                        tag(t, 0, sel(left, a, 1), sel(left, b, 0));
                        if (r == d || r == d - 1) break;
                        int side = r > d;
                        long H = Dd >> 1, child = side ? d + H : d - H;
                        push(t, side, D[child >> 1]);
                        d = child; Dd = H;
                    }
                }
            }
        }
    fix:                                                   // 5. fix bottom-up, branch-free
        for (int k = m - 1; k > 0; k--) {
            long q = path[k];
            const Node &t = D[q >> 1];
            double lo = min(t.v, min(t.lo[0], t.lo[1])), hi = max(t.v, max(t.hi[0], t.hi[1]));
            long L2 = q & -q;
            int isRight = (q & (L2 << 1)) != 0;
            Node &p = D[(isRight ? q - L2 : q + L2) >> 1];
            p.lo[isRight] = lo; p.hi[isRight] = hi;
        }
    }
    void shift(long i, long j, double x) { update(i, j, 1, x); }
    void scale(long i, long j, double x) { update(i, j, x, 0); }

    static inline double side_min(double ta, double tb, const Node &s, int side) {
        double x = ta * s.lo[side] + tb, y = ta * s.hi[side] + tb;
        return x < y ? x : y;
    }
    double minimum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root;
        double ta = 1, tb = 0;
        for (;;) {
            const Node &s = D[c >> 1];
            if (l <= c && c <= r) break;
            long h = L >> 1;
            int side = r > c;
            long first = side ? c + 1 : c - L + 1, last = side ? c + L - 1 : c - 1;
            if (l == first && r == last) return side_min(ta, tb, s, side);
            tb = ta * s.b[side] + tb; ta *= s.a[side];
            c = side ? c + h : c - h; L = h;
        }
        const Node &s = D[c >> 1];
        long h = L >> 1;
        double best = ta * s.v + tb;
        if (l < c) {
            if (l == c - L + 1) best = min(best, side_min(ta, tb, s, 0));
            else {
                double fa = ta * s.a[0], fb = ta * s.b[0] + tb;
                long d = c - h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    best = min(best, sel(l <= d, fa * t.v + fb, INFINITY));
                    best = min(best, sel(l <= d + 1, side_min(fa, fb, t, 1), INFINITY));
                    if (l == d || l == d + 1) break;
                    int side = l > d;
                    fb = fa * t.b[side] + fb; fa *= t.a[side];
                    long H = Dd >> 1;
                    d = side ? d + H : d - H; Dd = H;
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) best = min(best, side_min(ta, tb, s, 1));
            else {
                double fa = ta * s.a[1], fb = ta * s.b[1] + tb;
                long d = c + h, Dd = h;
                for (;;) {
                    const Node &t = D[d >> 1];
                    best = min(best, sel(r >= d, fa * t.v + fb, INFINITY));
                    best = min(best, sel(r >= d - 1, side_min(fa, fb, t, 0), INFINITY));
                    if (r == d || r == d - 1) break;
                    int side = r > d;
                    fb = fa * t.b[side] + fb; fa *= t.a[side];
                    long H = Dd >> 1;
                    d = side ? d + H : d - H; Dd = H;
                }
            }
        }
        return best;
    }
};

// ---------------------------------------------------------------- LHTreeE --
// The LH tree, unchanged algorithm, but node records stored in breadth-first
// (heap / Eytzinger) order instead of in-order: root at index 1, children of
// record k at 2k and 2k+1. The in-order position c is still tracked for the
// range logic. Levels keep only the prefix of records that can be reached,
// so memory stays as small as the in-order layout.
struct LHTreeE {
    struct Node { double al, bl, ar, br, v, ll, lh, rl, rh; };
    long n, N, root;
    int levels;
    vector<Node> D;
    vector<long> base;   // record of heap index k (level t) is D[base[t] + k]
    vector<long> path;   // heap indices of visited nodes
    vector<int> plev;    // their levels

    explicit LHTreeE(long n_) : n(n_) {
        int K = 2;
        while ((1L << K) - 1 < n) K++;
        N = (1L << K) - 1;
        root = (N + 1) >> 1;
        levels = K - 1;                         // node levels 0 .. K-2
        base.assign(levels, 0);
        long total = 0;
        for (int t = 0; t < levels; t++) {
            // nodes at level t: in-order positions (2j+1) * 2^(K-1-t), j = 0 .. 2^t - 1.
            // A node is reachable if its subtree starts at or before n.
            long L = 1L << (K - 1 - t), cnt = 0;
            long maxj = (n - 1) / (2 * L);                // node j's subtree starts at 2jL + 1 <= n
            cnt = min(1L << t, maxj + 1);
            base[t] = total - (1L << t);                  // so that D[base[t] + k] works for k in [2^t, 2^t + cnt)
            total += cnt;
        }
        D.assign(total, Node{1, 0, 1, 0, 0, 0, 0, 0, 0});
        path.assign(2 * K, 0); plev.assign(2 * K, 0);
    }
    size_t bytes() const { return D.size() * sizeof(Node); }
    inline Node &at(long k, int t) { return D[base[t] + k]; }
    inline const Node &at(long k, int t) const { return D[base[t] + k]; }

    static inline void map(double a, double b, double &lo, double &hi) {
        if (a >= 0) { lo = a * lo + b; hi = a * hi + b; }
        else { double x = lo; lo = a * hi + b; hi = a * x + b; }
    }
    static inline void tagL(Node &p, double a, double b) { p.al *= a; p.bl = a * p.bl + b; map(a, b, p.ll, p.lh); }
    static inline void tagR(Node &p, double a, double b) { p.ar *= a; p.br = a * p.br + b; map(a, b, p.rl, p.rh); }
    static inline void pushInto(Node &ch, double fa, double fb) {
        ch.al *= fa; ch.bl = fa * ch.bl + fb; ch.ar *= fa; ch.br = fa * ch.br + fb;
        ch.v = fa * ch.v + fb; map(fa, fb, ch.ll, ch.lh); map(fa, fb, ch.rl, ch.rh);
    }
    inline void pushL(Node &p, long kc, int tc) {
        if (p.al != 1 || p.bl != 0) { pushInto(at(kc, tc), p.al, p.bl); p.al = 1; p.bl = 0; }
    }
    inline void pushR(Node &p, long kc, int tc) {
        if (p.ar != 1 || p.br != 0) { pushInto(at(kc, tc), p.ar, p.br); p.ar = 1; p.br = 0; }
    }

    void update(long i, long j, double a, double b) {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0, m = 0;
        for (;;) {
            path[m] = k; plev[m++] = t;
            Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) { tagL(s, a, b); goto fix; }
                pushL(s, 2 * k, t + 1); c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) { tagR(s, a, b); goto fix; }
                pushR(s, 2 * k + 1, t + 1); c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        {
            Node &s = at(k, t);
            long h = L >> 1;
            s.v = a * s.v + b;
            if (l < c) {
                if (l == c - L + 1) tagL(s, a, b);
                else {
                    long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                    pushL(s, kd, td);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (l <= d) {
                            u.v = a * u.v + b; tagR(u, a, b);
                            if (l == d) break;
                            pushL(u, 2 * kd, td + 1); d -= H; Dd = H; kd = 2 * kd; td++;
                        } else if (l == d + 1) { tagR(u, a, b); break; }
                        else { pushR(u, 2 * kd + 1, td + 1); d += H; Dd = H; kd = 2 * kd + 1; td++; }
                    }
                }
            }
            if (r > c) {
                Node &s2 = at(k, t);
                if (r == c + L - 1) tagR(s2, a, b);
                else {
                    long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                    pushR(s2, kd, td);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (r >= d) {
                            u.v = a * u.v + b; tagL(u, a, b);
                            if (r == d) break;
                            pushR(u, 2 * kd + 1, td + 1); d += H; Dd = H; kd = 2 * kd + 1; td++;
                        } else if (r == d - 1) { tagL(u, a, b); break; }
                        else { pushL(u, 2 * kd, td + 1); d -= H; Dd = H; kd = 2 * kd; td++; }
                    }
                }
            }
        }
    fix:
        for (int q = m - 1; q > 0; q--) {
            long kk = path[q]; int tt = plev[q];
            const Node &u = at(kk, tt);
            double lo = min(u.v, min(u.ll, u.rl)), hi = max(u.v, max(u.lh, u.rh));
            Node &p = at(kk >> 1, tt - 1);
            if (kk & 1) { p.rl = lo; p.rh = hi; } else { p.ll = lo; p.lh = hi; }
        }
    }
    void shift(long i, long j, double x) { update(i, j, 1, x); }
    void scale(long i, long j, double x) { update(i, j, x, 0); }

    static inline double sideMin(double ta, double tb, double lo, double hi) { return ta * (ta >= 0 ? lo : hi) + tb; }
    double minimum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0;
        double ta = 1, tb = 0;
        for (;;) {
            const Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) return sideMin(ta, tb, s.ll, s.lh);
                tb = ta * s.bl + tb; ta *= s.al; c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) return sideMin(ta, tb, s.rl, s.rh);
                tb = ta * s.br + tb; ta *= s.ar; c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        const Node &s = at(k, t);
        long h = L >> 1;
        double best = ta * s.v + tb;
        if (l < c) {
            if (l == c - L + 1) best = min(best, sideMin(ta, tb, s.ll, s.lh));
            else {
                double fa = ta * s.al, fb = ta * s.bl + tb;
                long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                for (;;) {
                    const Node &u = at(kd, td);
                    if (l <= d) {
                        best = min(best, fa * u.v + fb);
                        best = min(best, sideMin(fa, fb, u.rl, u.rh));
                        if (l == d) break;
                        fb = fa * u.bl + fb; fa *= u.al; Dd >>= 1; d -= Dd; kd = 2 * kd; td++;
                    } else if (l == d + 1) { best = min(best, sideMin(fa, fb, u.rl, u.rh)); break; }
                    else { fb = fa * u.br + fb; fa *= u.ar; Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++; }
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) best = min(best, sideMin(ta, tb, s.rl, s.rh));
            else {
                double fa = ta * s.ar, fb = ta * s.br + tb;
                long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                for (;;) {
                    const Node &u = at(kd, td);
                    if (r >= d) {
                        best = min(best, fa * u.v + fb);
                        best = min(best, sideMin(fa, fb, u.ll, u.lh));
                        if (r == d) break;
                        fb = fa * u.br + fb; fa *= u.ar; Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++;
                    } else if (r == d - 1) { best = min(best, sideMin(fa, fb, u.ll, u.lh)); break; }
                    else { fb = fa * u.bl + fb; fa *= u.al; Dd >>= 1; d -= Dd; kd = 2 * kd; td++; }
                }
            }
        }
        return best;
    }
};

// ---------------------------------------------------------------- LHTreeC --
// LHTreeE (breadth-first layout) plus compact bottom nodes: a node whose
// children are pseudo-children (lowest set bit 2) never uses its tags, so the
// bottom level stores just its three values {left, own, right}: 24 bytes
// instead of 72. Upper levels keep the 9-number records.
struct LHTreeC {
    struct Node { double al, bl, ar, br, v, ll, lh, rl, rh; };
    struct Leaf { double lv, v, rv; };            // positions c-1, c, c+1
    long n, N, root;
    int levels, last;
    vector<Node> D;
    vector<Leaf> F;
    vector<long> base;   // upper level t: D[base[t] + k]; bottom level: F[base[last] + k]
    vector<long> path;
    vector<int> plev;

    explicit LHTreeC(long n_) : n(n_) {
        int K = 2;
        while ((1L << K) - 1 < n) K++;
        N = (1L << K) - 1;
        root = (N + 1) >> 1;
        levels = K - 1; last = levels - 1;
        base.assign(levels, 0);
        long totalD = 0, totalF = 0;
        for (int t = 0; t < levels; t++) {
            long L = 1L << (K - 1 - t);
            long cnt = min(1L << t, (n - 1) / (2 * L) + 1);   // node j's subtree starts at 2jL + 1
            if (t == last) { base[t] = totalF - (1L << t); totalF += cnt; }
            else { base[t] = totalD - (1L << t); totalD += cnt; }
        }
        D.assign(totalD, Node{1, 0, 1, 0, 0, 0, 0, 0, 0});
        F.assign(totalF, Leaf{0, 0, 0});
        path.assign(2 * K, 0); plev.assign(2 * K, 0);
    }
    size_t bytes() const { return D.size() * sizeof(Node) + F.size() * sizeof(Leaf); }
    inline Node &at(long k, int t) { return D[base[t] + k]; }
    inline const Node &at(long k, int t) const { return D[base[t] + k]; }
    inline Leaf &leaf(long k) { return F[base[last] + k]; }
    inline const Leaf &leaf(long k) const { return F[base[last] + k]; }

    static inline void map(double a, double b, double &lo, double &hi) {
        if (a >= 0) { lo = a * lo + b; hi = a * hi + b; }
        else { double x = lo; lo = a * hi + b; hi = a * x + b; }
    }
    static inline void tagL(Node &p, double a, double b) { p.al *= a; p.bl = a * p.bl + b; map(a, b, p.ll, p.lh); }
    static inline void tagR(Node &p, double a, double b) { p.ar *= a; p.br = a * p.br + b; map(a, b, p.rl, p.rh); }
    // push a tag into child (kc, tc), which may be a bottom node
    inline void pushTo(double fa, double fb, long kc, int tc) {
        if (tc == last) { Leaf &x = leaf(kc); x.lv = fa * x.lv + fb; x.v = fa * x.v + fb; x.rv = fa * x.rv + fb; return; }
        Node &ch = at(kc, tc);
        ch.al *= fa; ch.bl = fa * ch.bl + fb; ch.ar *= fa; ch.br = fa * ch.br + fb;
        ch.v = fa * ch.v + fb; map(fa, fb, ch.ll, ch.lh); map(fa, fb, ch.rl, ch.rh);
    }
    inline void pushL(Node &p, long kc, int tc) {
        if (p.al != 1 || p.bl != 0) { pushTo(p.al, p.bl, kc, tc); p.al = 1; p.bl = 0; }
    }
    inline void pushR(Node &p, long kc, int tc) {
        if (p.ar != 1 || p.br != 0) { pushTo(p.ar, p.br, kc, tc); p.ar = 1; p.br = 0; }
    }
    // Leaf work is the end of a path (no later load depends on it), so it is
    // done branch-free: compute all three, keep the covered ones.
    static inline void leafUpdate(Leaf &x, long c, long l, long r, double a, double b) {
        bool c0 = l <= c - 1 && c - 1 <= r, c1 = l <= c && c <= r, c2 = l <= c + 1 && c + 1 <= r;
        x.lv = sel(c0, a * x.lv + b, x.lv);
        x.v  = sel(c1, a * x.v + b, x.v);
        x.rv = sel(c2, a * x.rv + b, x.rv);
    }
    static inline double leafMin(const Leaf &x, long c, long l, long r, double ta, double tb) {
        bool c0 = l <= c - 1 && c - 1 <= r, c1 = l <= c && c <= r, c2 = l <= c + 1 && c + 1 <= r;
        double p = sel(c0, ta * x.lv + tb, INFINITY), q = sel(c1, ta * x.v + tb, INFINITY),
               w = sel(c2, ta * x.rv + tb, INFINITY);
        return min(p, min(q, w));
    }

    void update(long i, long j, double a, double b) {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0, m = 0;
        for (;;) {                                      // 1. descend
            path[m] = k; plev[m++] = t;
            if (t == last) { leafUpdate(leaf(k), c, l, r, a, b); goto fix; }
            Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) { tagL(s, a, b); goto fix; }
                pushL(s, 2 * k, t + 1); c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) { tagR(s, a, b); goto fix; }
                pushR(s, 2 * k + 1, t + 1); c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        {
            Node &s = at(k, t);                         // 2. split (an upper node)
            long h = L >> 1;
            s.v = a * s.v + b;
            if (l < c) {                                // 3. suffix walk
                if (l == c - L + 1) tagL(s, a, b);
                else {
                    long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                    pushL(s, kd, td);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        if (td == last) { leafUpdate(leaf(kd), d, l, r, a, b); break; }
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (l <= d) {
                            u.v = a * u.v + b; tagR(u, a, b);
                            if (l == d) break;
                            pushL(u, 2 * kd, td + 1); d -= H; Dd = H; kd = 2 * kd; td++;
                        } else if (l == d + 1) { tagR(u, a, b); break; }
                        else { pushR(u, 2 * kd + 1, td + 1); d += H; Dd = H; kd = 2 * kd + 1; td++; }
                    }
                }
            }
            if (r > c) {                                // 4. prefix walk
                Node &s2 = at(k, t);
                if (r == c + L - 1) tagR(s2, a, b);
                else {
                    long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                    pushR(s2, kd, td);
                    for (;;) {
                        path[m] = kd; plev[m++] = td;
                        if (td == last) { leafUpdate(leaf(kd), d, l, r, a, b); break; }
                        Node &u = at(kd, td);
                        long H = Dd >> 1;
                        if (r >= d) {
                            u.v = a * u.v + b; tagL(u, a, b);
                            if (r == d) break;
                            pushR(u, 2 * kd + 1, td + 1); d += H; Dd = H; kd = 2 * kd + 1; td++;
                        } else if (r == d - 1) { tagL(u, a, b); break; }
                        else { pushL(u, 2 * kd, td + 1); d -= H; Dd = H; kd = 2 * kd; td++; }
                    }
                }
            }
        }
    fix:                                                // 5. fix bottom-up
        for (int q = m - 1; q > 0; q--) {
            long kk = path[q]; int tt = plev[q];
            double lo, hi;
            if (tt == last) {
                const Leaf &x = leaf(kk);
                lo = min(x.v, min(x.lv, x.rv)); hi = max(x.v, max(x.lv, x.rv));
            } else {
                const Node &u = at(kk, tt);
                lo = min(u.v, min(u.ll, u.rl)); hi = max(u.v, max(u.lh, u.rh));
            }
            Node &p = at(kk >> 1, tt - 1);
            if (kk & 1) { p.rl = lo; p.rh = hi; } else { p.ll = lo; p.lh = hi; }
        }
    }
    void shift(long i, long j, double x) { update(i, j, 1, x); }
    void scale(long i, long j, double x) { update(i, j, x, 0); }

    static inline double sideMin(double ta, double tb, double lo, double hi) { return ta * (ta >= 0 ? lo : hi) + tb; }
    double minimum(long i, long j) const {
        long l = i + 1, r = j + 1, c = root, L = root, k = 1;
        int t = 0;
        double ta = 1, tb = 0;
        for (;;) {
            if (t == last) return leafMin(leaf(k), c, l, r, ta, tb);
            const Node &s = at(k, t);
            long h = L >> 1;
            if (r < c) {
                if (l == c - L + 1 && r == c - 1) return sideMin(ta, tb, s.ll, s.lh);
                tb = ta * s.bl + tb; ta *= s.al; c -= h; L = h; k = 2 * k; t++;
            } else if (l > c) {
                if (l == c + 1 && r == c + L - 1) return sideMin(ta, tb, s.rl, s.rh);
                tb = ta * s.br + tb; ta *= s.ar; c += h; L = h; k = 2 * k + 1; t++;
            } else break;
        }
        const Node &s = at(k, t);
        long h = L >> 1;
        double best = ta * s.v + tb;
        if (l < c) {
            if (l == c - L + 1) best = min(best, sideMin(ta, tb, s.ll, s.lh));
            else {
                double fa = ta * s.al, fb = ta * s.bl + tb;
                long d = c - h, Dd = h, kd = 2 * k; int td = t + 1;
                for (;;) {
                    if (td == last) { best = min(best, leafMin(leaf(kd), d, l, r, fa, fb)); break; }
                    const Node &u = at(kd, td);
                    if (l <= d) {
                        best = min(best, fa * u.v + fb);
                        best = min(best, sideMin(fa, fb, u.rl, u.rh));
                        if (l == d) break;
                        fb = fa * u.bl + fb; fa *= u.al; Dd >>= 1; d -= Dd; kd = 2 * kd; td++;
                    } else if (l == d + 1) { best = min(best, sideMin(fa, fb, u.rl, u.rh)); break; }
                    else { fb = fa * u.br + fb; fa *= u.ar; Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++; }
                }
            }
        }
        if (r > c) {
            if (r == c + L - 1) best = min(best, sideMin(ta, tb, s.rl, s.rh));
            else {
                double fa = ta * s.ar, fb = ta * s.br + tb;
                long d = c + h, Dd = h, kd = 2 * k + 1; int td = t + 1;
                for (;;) {
                    if (td == last) { best = min(best, leafMin(leaf(kd), d, l, r, fa, fb)); break; }
                    const Node &u = at(kd, td);
                    if (r >= d) {
                        best = min(best, fa * u.v + fb);
                        best = min(best, sideMin(fa, fb, u.ll, u.lh));
                        if (r == d) break;
                        fb = fa * u.br + fb; fa *= u.ar; Dd >>= 1; d += Dd; kd = 2 * kd + 1; td++;
                    } else if (r == d - 1) { best = min(best, sideMin(fa, fb, u.ll, u.lh)); break; }
                    else { fb = fa * u.bl + fb; fa *= u.al; Dd >>= 1; d -= Dd; kd = 2 * kd; td++; }
                }
            }
        }
        return best;
    }
};

// --------------------------------------------------------------- workload --
struct Op { int kind; int i, j; double x; };

static uint64_t rng_state;
static uint64_t next_u64() {  // splitmix64
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static long below(long m) { return (long)(next_u64() % (uint64_t)m); }

// Workload mix, set with the MIX environment variable:
//   mixed   (default, same as bench/benchmark.py) 1/3 each op, half the ranges short (< 64)
//   short   all ranges short;  long: all ranges uniform random
//   queries 80% Minimum;       updates: 80% Shift/Scale
static int p_short = 50, p_query = 33;
static vector<Op> workload(int n, int m, uint64_t seed, bool ints) {
    rng_state = seed;
    static const double alphas[] = {-1.0, 0.5, 1.5, -0.75};
    static const double ialphas[] = {-1, 0, 2, -2, 1};
    vector<Op> ops(m);
    for (auto &op : ops) {
        int i = (int)below(n), j;
        if (below(100) < p_short) j = i + (int)below(min(n - i, 64));
        else j = i + (int)below(n - i);
        int k = below(100) < p_query ? 2 : (int)below(2);
        double x = 0;
        if (k == 0) x = (double)(below(19) - 9);
        else if (k == 1) x = ints ? ialphas[below(5)] : alphas[below(4)];
        op = Op{k, i, j, x};
    }
    return ops;
}

template <class T>
static double run(T &t, const vector<Op> &ops, vector<double> *out) {
    auto t0 = chrono::steady_clock::now();
    double sink = 0;
    for (const Op &op : ops) {
        if (op.kind == 0) t.shift(op.i, op.j, op.x);
        else if (op.kind == 1) t.scale(op.i, op.j, op.x);
        else {
            double v = t.minimum(op.i, op.j);
            sink += v;
            if (out) out->push_back(v);
        }
    }
    auto t1 = chrono::steady_clock::now();
    if (sink == 12345.678) puts("");  // keep the result live
    return chrono::duration<double>(t1 - t0).count();
}

// ------------------------------------------------------------------ main --
static int check() {
    // Exact check against brute force: small integer values stay exact in doubles.
    int bad = 0;
    for (int n = 1; n <= 70; n++) {
        for (int seed = 0; seed < 40; seed++) {
            auto ops = workload(n, 40, 1000 * n + seed, true);
            LHTree lh(n); LHTreeE lb(n); LHTreeC lc(n); LHTreeBL lf(n); SegTree st(n); SegTreeFold sf(n); vector<double> v(n, 0);
            for (const Op &op : ops) {
                if (op.kind == 0) { lh.shift(op.i, op.j, op.x); lb.shift(op.i, op.j, op.x); lc.shift(op.i, op.j, op.x); lf.shift(op.i, op.j, op.x); st.shift(op.i, op.j, op.x); sf.shift(op.i, op.j, op.x);
                    for (int p = op.i; p <= op.j; p++) v[p] += op.x; }
                else if (op.kind == 1) { lh.scale(op.i, op.j, op.x); lb.scale(op.i, op.j, op.x); lc.scale(op.i, op.j, op.x); lf.scale(op.i, op.j, op.x); st.scale(op.i, op.j, op.x); sf.scale(op.i, op.j, op.x);
                    for (int p = op.i; p <= op.j; p++) v[p] *= op.x; }
                else {
                    double e = *min_element(v.begin() + op.i, v.begin() + op.j + 1);
                    if (lh.minimum(op.i, op.j) != e) bad++;
                    if (lb.minimum(op.i, op.j) != e) bad++;
                    if (lc.minimum(op.i, op.j) != e) bad++;
                    if (lf.minimum(op.i, op.j) != e) bad++;
                    if (sf.minimum(op.i, op.j) != e) bad++;
                    if (st.minimum(op.i, op.j) != e) bad++;
                    st.read_only_query = true;
                    if (st.minimum(op.i, op.j) != e) bad++;
                    st.read_only_query = false;
                    st.walk_query = true;
                    if (st.minimum(op.i, op.j) != e) bad++;
                    st.walk_query = false;
                }
            }
        }
    }
    printf("correctness: n = 1..70, 2800 random sequences, %d mismatches\n", bad);
    return bad;
}

// Median and a 95% bootstrap confidence interval for the median.
static void median_ci(vector<double> xs, double &med, double &lo, double &hi) {
    sort(xs.begin(), xs.end());
    med = xs[xs.size() / 2];
    uint64_t saved = rng_state;
    rng_state = 12345;
    vector<double> meds;
    for (int b = 0; b < 2000; b++) {
        vector<double> ys(xs.size());
        for (auto &y : ys) y = xs[below((long)xs.size())];
        sort(ys.begin(), ys.end());
        meds.push_back(ys[ys.size() / 2]);
    }
    sort(meds.begin(), meds.end());
    lo = meds[50]; hi = meds[1949];
    rng_state = saved;
}

static int env_int(const char *k, int dflt) { const char *v = getenv(k); return v ? atoi(v) : dflt; }

// Environment options:
//   MIX   = mixed | short | long | queries | updates   (workload, default mixed)
//   REPS  = interleaved repetitions per size (default 7)
//   OPS   = operations per run (default 2,000,000)
//   VARIANTS = all: also time the experimental LH variants (compact bottom,
//           branch-free walks); both are slower, see bench/RESULTS.md
//   ONLY  = seg | fold | lh | lhe | lhc | lhbl | none: build that structure once at the first size,
//           run the workload once, and exit (for cachegrind and peak RSS;
//           "none" only generates the workload, as a baseline to subtract)
int main(int argc, char **argv) {
    const char *mix = getenv("MIX");
    string name = mix ? mix : "mixed";
    if (name == "short") p_short = 100;
    else if (name == "long") p_short = 0;
    else if (name == "queries") p_query = 80;
    else if (name == "updates") p_query = 20;
    const int M = env_int("OPS", 2000000), REPS = env_int("REPS", 7);
    const bool all_variants = env_int("VARIANTS_ALL", 0) != 0 || (getenv("VARIANTS") && string(getenv("VARIANTS")) == "all");
    vector<int> sizes;
    for (int k = 1; k < argc; k++) sizes.push_back(atoi(argv[k]));
    if (sizes.empty()) sizes = {1000, 100000, 1000000, 1 << 20, 10000000};

    if (const char *only = getenv("ONLY")) {
        string o = only;
        int n = sizes[0];
        auto ops = workload(n, M, 42, false);
        double t = 0;
        size_t bytes = 0;
        if (o == "seg") { SegTree st(n); st.walk_query = true; bytes = st.bytes(); t = run(st, ops, nullptr); }
        else if (o == "fold") { SegTreeFold sf(n); bytes = sf.bytes(); t = run(sf, ops, nullptr); }
        else if (o == "lh") { LHTree lh(n); bytes = lh.bytes(); t = run(lh, ops, nullptr); }
        else if (o == "lhc") { LHTreeC lc(n); bytes = lc.bytes(); t = run(lc, ops, nullptr); }
        else if (o == "lhe") { LHTreeE le(n); bytes = le.bytes(); t = run(le, ops, nullptr); }
        else if (o == "lhbl") { LHTreeBL lb(n); bytes = lb.bytes(); t = run(lb, ops, nullptr); }
        printf("%s n=%d ops=%d time=%.3fs bytes=%zu\n", o.c_str(), n, M, t, bytes);
        return 0;
    }

    if (check()) return 1;
    printf("workload: %s\n", name.c_str());
    printf("%d random operations (1/3 Shift, 1/3 Scale, 1/3 Minimum), %d interleaved runs; "
           "median ns/op with 95%% bootstrap CI\n", M, REPS);
    printf("%10s  %-18s %24s %10s  %s\n", "n", "structure", "ns/op [95% CI]", "memory", "vs best segment tree");
    for (int n : sizes) {
        auto ops = workload(n, M, 42, false);
        vector<double> ts, tr, tw, tl, tf, tb, tc, tx;
        size_t bs = 0, bl = 0, bf = 0, bb = 0, bc = 0, bx = 0;
        vector<double> os, orr, ow, ol, of, ob, oc, ox;
        for (int rep = 0; rep < REPS; rep++) {
            { SegTree st(n); bs = st.bytes(); ts.push_back(run(st, ops, rep ? nullptr : &os)); }
            { SegTree st(n); st.read_only_query = true; tr.push_back(run(st, ops, rep ? nullptr : &orr)); }
            { SegTree st(n); st.walk_query = true; tw.push_back(run(st, ops, rep ? nullptr : &ow)); }
            { LHTree lh(n);  bl = lh.bytes(); tl.push_back(run(lh, ops, rep ? nullptr : &ol)); }
            { SegTreeFold sf(n); bf = sf.bytes(); tf.push_back(run(sf, ops, rep ? nullptr : &of)); }
            { LHTreeE lb(n); bb = lb.bytes(); tb.push_back(run(lb, ops, rep ? nullptr : &ob)); }
            if (all_variants) {
                { LHTreeC lc(n); bc = lc.bytes(); tc.push_back(run(lc, ops, rep ? nullptr : &oc)); }
                { LHTreeBL lf(n); bx = lf.bytes(); tx.push_back(run(lf, ops, rep ? nullptr : &ox)); }
            }
        }
        for (size_t k = 0; k < os.size(); k++)
            if (fabs(os[k] - ol[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                fabs(os[k] - orr[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                fabs(os[k] - of[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                fabs(os[k] - ow[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                fabs(os[k] - ob[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                (all_variants && (fabs(os[k] - oc[k]) > 1e-9 * max(1.0, fabs(os[k])) ||
                                  fabs(os[k] - ox[k]) > 1e-9 * max(1.0, fabs(os[k]))))) { printf("answers differ at query %zu\n", k); return 1; }
        // The segment tree is reported with the best of its three query styles.
        struct Row { const char *name; vector<double> *t; size_t bytes; };
        vector<double> *best = &ts;
        const char *bname = "segment tree (pushing query)";
        auto med = [&](vector<double> &v) { vector<double> c = v; sort(c.begin(), c.end()); return c[c.size() / 2]; };
        if (med(tr) < med(*best)) { best = &tr; bname = "segment tree (recursive RO query)"; }
        if (med(tw) < med(*best)) { best = &tw; bname = "segment tree (walk query)"; }
        double mb, lb, hb;
        median_ci(*best, mb, lb, hb);
        vector<Row> rows = {Row{bname, best, bs}, Row{"folded seg. tree", &tf, bf},
                            Row{"LH tree, in-order layout", &tl, bl}, Row{"LH tree (BFS layout)", &tb, bb}};
        if (all_variants) {
            rows.push_back(Row{"LH tree, BFS + compact bottom", &tc, bc});
            rows.push_back(Row{"LH tree, branch-free walks", &tx, bx});
        }
        for (Row row : rows) {
            double m, lo, hi;
            median_ci(*row.t, m, lo, hi);
            printf("%10d  %-34s %7.1f [%6.1f,%6.1f] %7.1f MB", n, row.name, m / M * 1e9, lo / M * 1e9, hi / M * 1e9,
                   row.bytes / 1048576.0);
            if (row.t != best) printf("  %.2fx time, %.2fx memory", m / mb, (double)row.bytes / bs);
            printf("\n");
        }
    }
}
