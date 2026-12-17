"""Baseline: iterative lazy segment tree (AtCoder library design) for the same
operations, specialized and inlined for speed. Used only for benchmarking."""


class LazySegTree:
    def __init__(self, n):
        self.n = n
        log = max(1, (n - 1).bit_length())
        self.log = log
        self.size = size = 1 << log
        self.mn = [0] * (2 * size)
        self.mx = [0] * (2 * size)
        self.la = [1] * size
        self.lb = [0] * size

    def _push(self, k):
        a = self.la[k]; b = self.lb[k]
        if a == 1 and b == 0:
            return
        mn, mx, la, lb, size = self.mn, self.mx, self.la, self.lb, self.size
        for c in (2 * k, 2 * k + 1):
            lo = mn[c]; hi = mx[c]
            if a >= 0:
                mn[c] = a * lo + b; mx[c] = a * hi + b
            else:
                mn[c] = a * hi + b; mx[c] = a * lo + b
            if c < size:
                lb[c] = a * lb[c] + b; la[c] = a * la[c]
        la[k] = 1; lb[k] = 0

    def _apply(self, l, r, a, b):  # half-open [l, r)
        mn, mx, la, lb, size, log = self.mn, self.mx, self.la, self.lb, self.size, self.log
        push = self._push
        l += size; r += size
        for i in range(log, 0, -1):
            if ((l >> i) << i) != l: push(l >> i)
            if ((r >> i) << i) != r: push((r - 1) >> i)
        l2, r2 = l, r
        while l < r:
            if l & 1:
                lo = mn[l]; hi = mx[l]
                if a >= 0: mn[l] = a * lo + b; mx[l] = a * hi + b
                else: mn[l] = a * hi + b; mx[l] = a * lo + b
                if l < size: lb[l] = a * lb[l] + b; la[l] = a * la[l]
                l += 1
            if r & 1:
                r -= 1
                lo = mn[r]; hi = mx[r]
                if a >= 0: mn[r] = a * lo + b; mx[r] = a * hi + b
                else: mn[r] = a * hi + b; mx[r] = a * lo + b
                if r < size: lb[r] = a * lb[r] + b; la[r] = a * la[r]
            l >>= 1; r >>= 1
        l, r = l2, r2
        for i in range(1, log + 1):
            if ((l >> i) << i) != l:
                k = l >> i
                x, y = mn[2 * k], mn[2 * k + 1]; mn[k] = x if x < y else y
                x, y = mx[2 * k], mx[2 * k + 1]; mx[k] = x if x > y else y
            if ((r >> i) << i) != r:
                k = (r - 1) >> i
                x, y = mn[2 * k], mn[2 * k + 1]; mn[k] = x if x < y else y
                x, y = mx[2 * k], mx[2 * k + 1]; mx[k] = x if x > y else y

    def shift(self, i, j, d):
        self._apply(i, j + 1, 1, d)

    def scale(self, i, j, a):
        self._apply(i, j + 1, a, 0)

    def minimum(self, i, j):
        mn, size, log = self.mn, self.size, self.log
        push = self._push
        l = i + size; r = j + 1 + size
        for k in range(log, 0, -1):
            if ((l >> k) << k) != l: push(l >> k)
            if ((r >> k) << k) != r: push((r - 1) >> k)
        res = None
        while l < r:
            if l & 1:
                v = mn[l]
                if res is None or v < res: res = v
                l += 1
            if r & 1:
                r -= 1
                v = mn[r]
                if res is None or v < res: res = v
            l >>= 1; r >>= 1
        return res
