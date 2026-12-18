"""Baseline: iterative lazy segment tree (AtCoder Library design) for the same
operations, with the same optimizations as lh_tree.py: flat arrays, loops instead
of recursion, and the push step written out inline (no helper calls).
Used for benchmarking and tested in test_lh_tree.py.

Memory: 2s entries each for mn and mx, s each for the tags la and lb, where s is
the smallest power of two >= n. That is 6s array entries in total.
"""


class LazySegTree:
    def __init__(self, n):
        if not isinstance(n, int) or n < 1:
            raise ValueError("n must be a positive integer")
        self.n = n
        log = max(1, (n - 1).bit_length())
        self.log = log
        self.size = size = 1 << log
        self.mn = [0] * (2 * size)
        self.mx = [0] * (2 * size)
        self.la = [1] * size
        self.lb = [0] * size

    def shift(self, i, j, d):
        self._apply(i, j, 1, d)

    def scale(self, i, j, a):
        self._apply(i, j, a, 0)

    def _apply(self, i, j, a, b):
        if not (0 <= i <= j < self.n):
            raise IndexError(f"need 0 <= i <= j < {self.n}, got i={i}, j={j}")
        mn, mx, la, lb, size, log = self.mn, self.mx, self.la, self.lb, self.size, self.log
        l = i + size
        r = j + 1 + size
        for t in range(log, 0, -1):
            if ((l >> t) << t) != l:
                k = l >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
            if ((r >> t) << t) != r:
                k = (r - 1) >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
        l2, r2 = l, r
        while l < r:
            if l & 1:
                if a >= 0:
                    mn[l] = a * mn[l] + b; mx[l] = a * mx[l] + b
                else:
                    x = mn[l]; mn[l] = a * mx[l] + b; mx[l] = a * x + b
                if l < size:
                    la[l] *= a; lb[l] = a * lb[l] + b
                l += 1
            if r & 1:
                r -= 1
                if a >= 0:
                    mn[r] = a * mn[r] + b; mx[r] = a * mx[r] + b
                else:
                    x = mn[r]; mn[r] = a * mx[r] + b; mx[r] = a * x + b
                if r < size:
                    la[r] *= a; lb[r] = a * lb[r] + b
            l >>= 1
            r >>= 1
        l, r = l2, r2
        for t in range(1, log + 1):
            if ((l >> t) << t) != l:
                k = l >> t
                x = mn[2 * k]; y = mn[2 * k + 1]; mn[k] = x if x < y else y
                x = mx[2 * k]; y = mx[2 * k + 1]; mx[k] = x if x > y else y
            if ((r >> t) << t) != r:
                k = (r - 1) >> t
                x = mn[2 * k]; y = mn[2 * k + 1]; mn[k] = x if x < y else y
                x = mx[2 * k]; y = mx[2 * k + 1]; mx[k] = x if x > y else y

    def minimum(self, i, j):
        if not (0 <= i <= j < self.n):
            raise IndexError(f"need 0 <= i <= j < {self.n}, got i={i}, j={j}")
        mn, mx, la, lb, size, log = self.mn, self.mx, self.la, self.lb, self.size, self.log
        l = i + size
        r = j + 1 + size
        for t in range(log, 0, -1):
            if ((l >> t) << t) != l:
                k = l >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
            if ((r >> t) << t) != r:
                k = (r - 1) >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
        best = None
        while l < r:
            if l & 1:
                x = mn[l]
                if best is None or x < best: best = x
                l += 1
            if r & 1:
                r -= 1
                x = mn[r]
                if best is None or x < best: best = x
            l >>= 1
            r >>= 1
        return best

    def maximum(self, i, j):
        if not (0 <= i <= j < self.n):
            raise IndexError(f"need 0 <= i <= j < {self.n}, got i={i}, j={j}")
        mn, mx, la, lb, size, log = self.mn, self.mx, self.la, self.lb, self.size, self.log
        l = i + size
        r = j + 1 + size
        for t in range(log, 0, -1):
            if ((l >> t) << t) != l:
                k = l >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
            if ((r >> t) << t) != r:
                k = (r - 1) >> t
                la_ = la[k]; lb_ = lb[k]
                if la_ != 1 or lb_ != 0:                    # push node k's tag into its children
                    c = 2 * k
                    if la_ >= 0:
                        mn[c] = la_ * mn[c] + lb_; mx[c] = la_ * mx[c] + lb_
                        mn[c + 1] = la_ * mn[c + 1] + lb_; mx[c + 1] = la_ * mx[c + 1] + lb_
                    else:
                        x = mn[c]; mn[c] = la_ * mx[c] + lb_; mx[c] = la_ * x + lb_
                        x = mn[c + 1]; mn[c + 1] = la_ * mx[c + 1] + lb_; mx[c + 1] = la_ * x + lb_
                    if c < size:
                        la[c] *= la_; lb[c] = la_ * lb[c] + lb_
                        la[c + 1] *= la_; lb[c + 1] = la_ * lb[c + 1] + lb_
                    la[k] = 1; lb[k] = 0
        best = None
        while l < r:
            if l & 1:
                x = mx[l]
                if best is None or x > best: best = x
                l += 1
            if r & 1:
                r -= 1
                x = mx[r]
                if best is None or x > best: best = x
            l >>= 1
            r >>= 1
        return best
