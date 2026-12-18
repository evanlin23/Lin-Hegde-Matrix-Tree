"""Lin-Hegde Matrix Tree (LH tree).

Stores a sequence of n numbers (any n >= 1), all initially 0, and supports

    shift(i, j, delta)   add delta to every value in positions i..j
    scale(i, j, alpha)   multiply every value in positions i..j by alpha
    minimum(i, j)        smallest value in positions i..j
    maximum(i, j)        largest value in positions i..j

in O(log n) time each. Ranges are inclusive and 0-indexed. alpha may be any
number, including negative values and 0. LHTree(n, lazy=True) makes Init O(1).

Tags. A tag (a, b) is the map x -> a*x + b. Tags compose with multiplication
and addition only, so integer and Fraction inputs give exact answers.

Layout. Pad n up to N = 2^K - 1 (N >= 3) and use 1-based coordinates
q = position + 1. Even q are real nodes; odd q are "pseudo-children" held by
their parent. A real node q with lowest set bit L covers q-L+1 .. q+L-1, and
its children are q -/+ L/2 (pseudo-children when L = 2). Node q's data is in
slot q >> 1 of flat arrays, so there are no node objects or pointers:

    V        the node's own value
    AL, BL   tag on the whole left subtree
    AR, BR   tag on the whole right subtree
    LL, LH   min / max of the left subtree, with the left tag applied
    RL, RH   min / max of the right subtree, with the right tag applied

All of these exclude the tags of the node's ancestors. For L = 2 the left
"subtree" is one pseudo-child, so LL = LH is its value (likewise RL = RH).

Update walks down to the node where i..j splits, then walks one path down each
side. Before entering a child it pushes the parent's tag on that side into the
child. So on the way back up that tag is the identity, and fixing the parent's
side interval needs only comparisons.

Padded positions are never updated or queried. A stored interval that includes
padding is only read when its subtree lies entirely inside a query, which never
happens, so padding cannot affect any answer.

The push and tag steps are written out inline instead of as helper functions:
function calls are slow in CPython.
"""


class _Ones(dict):
    """Sparse array whose unset entries read as 1."""
    __slots__ = ()

    def __missing__(self, key):
        return 1


class _Zeros(dict):
    """Sparse array whose unset entries read as 0."""
    __slots__ = ()

    def __missing__(self, key):
        return 0


class LHTree:
    def __init__(self, n, lazy=False):
        """Init(n). With lazy=True, storage is created on first write: O(1)."""
        if not isinstance(n, int) or n < 1:
            raise ValueError("n must be a positive integer")
        self.n = n
        N = (1 << max(2, n.bit_length())) - 1   # smallest 2^K - 1 >= n, at least 3
        self.N = N
        self.root = c = L = (N + 1) >> 1
        # Only nodes whose subtree reaches a real position (q <= n) are ever
        # touched, and the largest of them lies on the path from the root to n.
        # Allocating only up to it keeps memory at most 3/4 of a standard
        # lazy segment tree's for every n (see the paper, Section 6).
        top = c
        while L > 2:
            L >>= 1
            c = c + L if c < n else c - L
            if c > top:
                top = c
        self.slots = S = (top >> 1) + 1
        self.visits = 0  # real nodes entered by the last update
        if lazy:
            ones, zeros = _Ones, _Zeros
        else:
            ones = lambda: [1] * S
            zeros = lambda: [0] * S
        self.AL, self.BL, self.AR, self.BR = ones(), zeros(), ones(), zeros()
        self.V = zeros()
        self.LL, self.LH, self.RL, self.RH = zeros(), zeros(), zeros(), zeros()

    # ---- public operations -------------------------------------------------

    def shift(self, i, j, delta):
        self._update(i, j, 1, delta)

    def scale(self, i, j, alpha):
        self._update(i, j, alpha, 0)

    def minimum(self, i, j):
        return self._min(i, j, 1)

    def maximum(self, i, j):
        # max(x) = -min(-x): start the query with the tag x -> -x
        return -self._min(i, j, -1)

    def values(self):
        """All n values, for testing. O(n log n)."""
        return [self._min(p, p, 1) for p in range(self.n)]

    # ---- internals ---------------------------------------------------------

    def _check(self, i, j):
        if not (0 <= i <= j < self.n):
            raise IndexError(f"need 0 <= i <= j < {self.n}, got i={i}, j={j}")

    def _update(self, i, j, a, b):
        if not (0 <= i <= j < self.n):
            self._check(i, j)
        AL, BL, AR, BR, V = self.AL, self.BL, self.AR, self.BR, self.V
        LL, LH, RL, RH = self.LL, self.LH, self.RL, self.RH
        l = i + 1
        r = j + 1
        c = L = self.root
        path = []   # visited nodes, parents before children

        # 1. Descend while l..r lies inside one side of c.
        while True:
            path.append(c)
            s = c >> 1
            h = L >> 1
            if r < c:
                if l == c - L + 1 and r == c - 1:       # exactly the left side
                    AL[s] *= a; BL[s] = a * BL[s] + b    # tag whole left side
                    if a >= 0:
                        LL[s] = a * LL[s] + b; LH[s] = a * LH[s] + b
                    else:
                        x = LL[s]; LL[s] = a * LH[s] + b; LH[s] = a * x + b
                    break
                cs = (c - h) >> 1
                fa = AL[s]; fb = BL[s]
                if fa != 1 or fb != 0:                     # push left tag into child cs
                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                    V[cs] = fa * V[cs] + fb
                    if fa >= 0:
                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                    else:
                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                    AL[s] = 1; BL[s] = 0
                c -= h; L = h
            elif l > c:
                if l == c + 1 and r == c + L - 1:       # exactly the right side
                    AR[s] *= a; BR[s] = a * BR[s] + b    # tag whole right side
                    if a >= 0:
                        RL[s] = a * RL[s] + b; RH[s] = a * RH[s] + b
                    else:
                        x = RL[s]; RL[s] = a * RH[s] + b; RH[s] = a * x + b
                    break
                cs = (c + h) >> 1
                fa = AR[s]; fb = BR[s]
                if fa != 1 or fb != 0:                     # push right tag into child cs
                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                    V[cs] = fa * V[cs] + fb
                    if fa >= 0:
                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                    else:
                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                    AR[s] = 1; BR[s] = 0
                c += h; L = h
            else:
                # 2. Split node: l <= c <= r.
                V[s] = a * V[s] + b
                # 3. Left part l..c-1: a suffix of the left subtree.
                if l < c:
                    if l == c - L + 1:
                        AL[s] *= a; BL[s] = a * BL[s] + b    # tag whole left side
                        if a >= 0:
                            LL[s] = a * LL[s] + b; LH[s] = a * LH[s] + b
                        else:
                            x = LL[s]; LL[s] = a * LH[s] + b; LH[s] = a * x + b
                    else:
                        d = c - h; D = h; cs = d >> 1
                        fa = AL[s]; fb = BL[s]
                        if fa != 1 or fb != 0:                     # push left tag into child cs
                            AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                            AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                            V[cs] = fa * V[cs] + fb
                            if fa >= 0:
                                LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                            else:
                                x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                            AL[s] = 1; BL[s] = 0
                        while True:                     # every node here is partly covered
                            path.append(d)
                            t = d >> 1
                            H = D >> 1
                            if l <= d:                  # d and its whole right side
                                V[t] = a * V[t] + b
                                AR[t] *= a; BR[t] = a * BR[t] + b    # tag whole right side
                                if a >= 0:
                                    RL[t] = a * RL[t] + b; RH[t] = a * RH[t] + b
                                else:
                                    x = RL[t]; RL[t] = a * RH[t] + b; RH[t] = a * x + b
                                if l == d:
                                    break
                                cs = (d - H) >> 1       # left side is partly covered
                                fa = AL[t]; fb = BL[t]
                                if fa != 1 or fb != 0:                     # push left tag into child cs
                                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                                    V[cs] = fa * V[cs] + fb
                                    if fa >= 0:
                                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                                    else:
                                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                                    AL[t] = 1; BL[t] = 0
                                d -= H; D = H
                            elif l == d + 1:            # exactly the right side
                                AR[t] *= a; BR[t] = a * BR[t] + b    # tag whole right side
                                if a >= 0:
                                    RL[t] = a * RL[t] + b; RH[t] = a * RH[t] + b
                                else:
                                    x = RL[t]; RL[t] = a * RH[t] + b; RH[t] = a * x + b
                                break
                            else:
                                cs = (d + H) >> 1
                                fa = AR[t]; fb = BR[t]
                                if fa != 1 or fb != 0:                     # push right tag into child cs
                                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                                    V[cs] = fa * V[cs] + fb
                                    if fa >= 0:
                                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                                    else:
                                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                                    AR[t] = 1; BR[t] = 0
                                d += H; D = H
                # 4. Right part c+1..r: a prefix of the right subtree.
                if r > c:
                    if r == c + L - 1:
                        AR[s] *= a; BR[s] = a * BR[s] + b    # tag whole right side
                        if a >= 0:
                            RL[s] = a * RL[s] + b; RH[s] = a * RH[s] + b
                        else:
                            x = RL[s]; RL[s] = a * RH[s] + b; RH[s] = a * x + b
                    else:
                        d = c + h; D = h; cs = d >> 1
                        fa = AR[s]; fb = BR[s]
                        if fa != 1 or fb != 0:                     # push right tag into child cs
                            AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                            AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                            V[cs] = fa * V[cs] + fb
                            if fa >= 0:
                                LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                            else:
                                x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                            AR[s] = 1; BR[s] = 0
                        while True:
                            path.append(d)
                            t = d >> 1
                            H = D >> 1
                            if r >= d:                  # d and its whole left side
                                V[t] = a * V[t] + b
                                AL[t] *= a; BL[t] = a * BL[t] + b    # tag whole left side
                                if a >= 0:
                                    LL[t] = a * LL[t] + b; LH[t] = a * LH[t] + b
                                else:
                                    x = LL[t]; LL[t] = a * LH[t] + b; LH[t] = a * x + b
                                if r == d:
                                    break
                                cs = (d + H) >> 1
                                fa = AR[t]; fb = BR[t]
                                if fa != 1 or fb != 0:                     # push right tag into child cs
                                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                                    V[cs] = fa * V[cs] + fb
                                    if fa >= 0:
                                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                                    else:
                                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                                    AR[t] = 1; BR[t] = 0
                                d += H; D = H
                            elif r == d - 1:            # exactly the left side
                                AL[t] *= a; BL[t] = a * BL[t] + b    # tag whole left side
                                if a >= 0:
                                    LL[t] = a * LL[t] + b; LH[t] = a * LH[t] + b
                                else:
                                    x = LL[t]; LL[t] = a * LH[t] + b; LH[t] = a * x + b
                                break
                            else:
                                cs = (d - H) >> 1
                                fa = AL[t]; fb = BL[t]
                                if fa != 1 or fb != 0:                     # push left tag into child cs
                                    AL[cs] *= fa; BL[cs] = fa * BL[cs] + fb
                                    AR[cs] *= fa; BR[cs] = fa * BR[cs] + fb
                                    V[cs] = fa * V[cs] + fb
                                    if fa >= 0:
                                        LL[cs] = fa * LL[cs] + fb; LH[cs] = fa * LH[cs] + fb
                                        RL[cs] = fa * RL[cs] + fb; RH[cs] = fa * RH[cs] + fb
                                    else:
                                        x = LL[cs]; LL[cs] = fa * LH[cs] + fb; LH[cs] = fa * x + fb
                                        x = RL[cs]; RL[cs] = fa * RH[cs] + fb; RH[cs] = fa * x + fb
                                    AL[t] = 1; BL[t] = 0
                                d -= H; D = H
                break

        # 5. Fix: copy each visited node's interval into its parent's side
        # interval, children first. The parent's tag on that side was pushed
        # on the way down, so it is the identity and no arithmetic is needed.
        self.visits = len(path)
        for k in range(len(path) - 1, 0, -1):
            c = path[k]
            s = c >> 1
            lo = V[s]; hi = lo
            x = LL[s]
            if x < lo: lo = x
            x = RL[s]
            if x < lo: lo = x
            x = LH[s]
            if x > hi: hi = x
            x = RH[s]
            if x > hi: hi = x
            L = c & -c
            if c & (L << 1):                            # c is a right child
                p = (c - L) >> 1
                RL[p] = lo; RH[p] = hi
            else:
                p = (c + L) >> 1
                LL[p] = lo; LH[p] = hi

    def _min(self, i, j, sign):
        """min over i..j of sign * value. Reads only; never pushes."""
        if not (0 <= i <= j < self.n):
            self._check(i, j)
        AL, BL, AR, BR, V = self.AL, self.BL, self.AR, self.BR, self.V
        LL, LH, RL, RH = self.LL, self.LH, self.RL, self.RH
        l = i + 1
        r = j + 1
        c = L = self.root
        ta = sign; tb = 0       # composition of the tags above c

        # 1. Descend while l..r lies inside one side of c.
        while True:
            s = c >> 1
            h = L >> 1
            if r < c:
                if l == c - L + 1 and r == c - 1:       # whole left side (or pseudo)
                    return ta * (LL[s] if ta >= 0 else LH[s]) + tb
                tb = ta * BL[s] + tb; ta = ta * AL[s]; c -= h; L = h
            elif l > c:
                if l == c + 1 and r == c + L - 1:
                    return ta * (RL[s] if ta >= 0 else RH[s]) + tb
                tb = ta * BR[s] + tb; ta = ta * AR[s]; c += h; L = h
            else:
                break

        # 2. Split node.
        best = ta * V[s] + tb
        # 3. Left part: suffix walk.
        if l < c:
            if l == c - L + 1:
                x = ta * (LL[s] if ta >= 0 else LH[s]) + tb
                if x < best: best = x
            else:
                fb = ta * BL[s] + tb; fa = ta * AL[s]
                d = c - h; D = h
                while True:
                    t = d >> 1
                    if l <= d:
                        x = fa * V[t] + fb
                        if x < best: best = x
                        x = fa * (RL[t] if fa >= 0 else RH[t]) + fb
                        if x < best: best = x
                        if l == d:
                            break
                        fb = fa * BL[t] + fb; fa = fa * AL[t]; D >>= 1; d -= D
                    elif l == d + 1:
                        x = fa * (RL[t] if fa >= 0 else RH[t]) + fb
                        if x < best: best = x
                        break
                    else:
                        fb = fa * BR[t] + fb; fa = fa * AR[t]; D >>= 1; d += D
        # 4. Right part: prefix walk.
        if r > c:
            if r == c + L - 1:
                x = ta * (RL[s] if ta >= 0 else RH[s]) + tb
                if x < best: best = x
            else:
                fb = ta * BR[s] + tb; fa = ta * AR[s]
                d = c + h; D = h
                while True:
                    t = d >> 1
                    if r >= d:
                        x = fa * V[t] + fb
                        if x < best: best = x
                        x = fa * (LL[t] if fa >= 0 else LH[t]) + fb
                        if x < best: best = x
                        if r == d:
                            break
                        fb = fa * BR[t] + fb; fa = fa * AR[t]; D >>= 1; d += D
                    elif r == d - 1:
                        x = fa * (LL[t] if fa >= 0 else LH[t]) + fb
                        if x < best: best = x
                        break
                    else:
                        fb = fa * BL[t] + fb; fa = fa * AL[t]; D >>= 1; d -= D
        return best
