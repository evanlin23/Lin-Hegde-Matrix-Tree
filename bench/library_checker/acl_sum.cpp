// Range Affine Range Sum with the AtCoder Library lazy segment tree: the
// standard reference solution. Build with -I <path to ac-library>.
#include <atcoder/lazysegtree>
#include <atcoder/modint>
#include "io.hpp"

using mint = atcoder::static_modint<998244353>;
struct S { mint sum; int size; };
struct F { mint b, c; };
S op(S x, S y) { return {x.sum + y.sum, x.size + y.size}; }
S e() { return {0, 0}; }
S mapping(F f, S x) { return {f.b * x.sum + f.c * x.size, x.size}; }
F composition(F f, F g) { return {f.b * g.b, f.b * g.c + f.c}; }
F id() { return {1, 0}; }

int main() {
    Input in; std::vector<uint32_t> a; std::vector<Query> qs;
    read_all(in, a, qs);
    Output out;
    Timer t;
    std::vector<S> init(a.size());
    for (size_t i = 0; i < a.size(); i++) init[i] = {mint::raw(a[i]), 1};
    atcoder::lazy_segtree<S, op, e, F, mapping, composition, id> seg(init);
    for (const Query &q : qs) {
        if (q.t == 0) seg.apply(q.l, q.r, F{mint::raw(q.b), mint::raw(q.c)});
        else out.u32(seg.prod(q.l, q.r).sum.val());
    }
    size_t size = 1;
    while (size < a.size()) size <<= 1;   // ACL's internal size: 2*size nodes, size tags
    fprintf(stderr, "ds_ms %.3f bytes %zu\n", t.ms(), 2 * size * sizeof(S) + size * sizeof(F));
}
