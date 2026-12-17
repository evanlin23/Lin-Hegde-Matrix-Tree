"""Lin-Hegde Matrix Tree (LH tree).

Stores a sequence of n = 2^k - 1 numbers, all initially 0, and supports

    shift(i, j, delta)   add delta to every value in positions i..j
    scale(i, j, alpha)   multiply every value in positions i..j by alpha
    minimum(i, j)        smallest value in positions i..j
    maximum(i, j)        largest value in positions i..j

in O(log n) time each, and Init in O(1) time. Ranges are inclusive and
0-indexed. alpha may be any number, including negative values and 0.

Each tag is an affine map v -> a*v + b, stored as a pair (a, b). Tags are
composed by multiplication and addition only (no division), so integer and
Fraction inputs give exact answers.

Layout. A tree of height H = log2(n+1) - 2 has (n-1)/2 real nodes. A node of
height h with index idx covers positions idx - (2^(h+1) - 1) .. idx + (2^(h+1) - 1).
Its children have height h-1 and indices idx -/+ 2^h. A node of height 0 has
no real children: its left and right "pseudo-children" are the single
positions idx-1 and idx+1, and their values live in the node's left and
right tags.

Invariant. node.lo / node.hi are the min / max of the node's subtree after
applying the node's own three tags and those of its descendants, but before
applying any ancestor's tags. A child that has not been created yet stands
for a subtree of zeros, so its interval is [0, 0].
"""

IDENTITY = (1, 0)


def compose(f, g):
    """Return f after g: x -> f(g(x))."""
    return (f[0] * g[0], f[0] * g[1] + f[1])


def map_interval(f, lo, hi):
    """Image of [lo, hi] under x -> a*x + b. A negative a swaps the ends."""
    a, b = f
    if a >= 0:
        return a * lo + b, a * hi + b
    return a * hi + b, a * lo + b


class Node:
    __slots__ = ("h", "idx", "tag_l", "tag", "tag_r", "lo", "hi", "left", "right")

    def __init__(self, h, idx):
        self.h = h
        self.idx = idx
        self.tag_l = IDENTITY   # applies to the whole left subtree
        self.tag = IDENTITY     # applies to position idx
        self.tag_r = IDENTITY   # applies to the whole right subtree
        self.lo = 0
        self.hi = 0
        self.left = None
        self.right = None

    def half(self):
        """Number of positions in each child subtree (real or pseudo)."""
        return 2 ** (self.h + 1) - 1


class LHTree:
    def __init__(self, n):
        """Init(n): O(1). Only the root is created."""
        if n < 1 or (n + 1) & n:
            raise ValueError("n must be 2^k - 1 for some k >= 1")
        self.n = n
        self.visits = 0  # real nodes entered by the last operation
        if n == 1:
            self.single = 0      # n = 1: just store the one value
            self.root = None
        else:
            self.single = None
            self.root = Node((n + 1).bit_length() - 3, (n - 1) // 2)

    # ---- public operations -------------------------------------------------

    def shift(self, i, j, delta):
        self._update(i, j, (1, delta))

    def scale(self, i, j, alpha):
        self._update(i, j, (alpha, 0))

    def minimum(self, i, j):
        return self._query(i, j)[0]

    def maximum(self, i, j):
        return self._query(i, j)[1]

    def values(self):
        """All n values, for testing. O(n)."""
        return [self.minimum(p, p) for p in range(self.n)]

    # ---- internals ---------------------------------------------------------

    def _check(self, i, j):
        if not (0 <= i <= j < self.n):
            raise IndexError(f"need 0 <= i <= j < {self.n}, got i={i}, j={j}")
        self.visits = 0

    def _update(self, i, j, f):
        self._check(i, j)
        if self.root is None:
            self.single = f[0] * self.single + f[1]
        else:
            self._update_node(self.root, i, j, f)

    def _query(self, i, j):
        self._check(i, j)
        if self.root is None:
            return self.single, self.single
        return self._query_node(self.root, i, j, IDENTITY)

    @staticmethod
    def _child_interval(child):
        return (0, 0) if child is None else (child.lo, child.hi)

    def _fix(self, node):
        """Restore the invariant at node from its tags and children."""
        v = node.tag[1]  # tag applied to the original value 0
        l_lo, l_hi = map_interval(node.tag_l, *self._child_interval(node.left))
        r_lo, r_hi = map_interval(node.tag_r, *self._child_interval(node.right))
        node.lo = min(v, l_lo, r_lo)
        node.hi = max(v, l_hi, r_hi)

    def _push(self, node, side):
        """Move node's left/right tag down into that child (creating it)."""
        child = getattr(node, side)
        if child is None:
            off = 2 ** node.h
            child = Node(node.h - 1, node.idx - off if side == "left" else node.idx + off)
            setattr(node, side, child)
        f = node.tag_l if side == "left" else node.tag_r
        if f != IDENTITY:
            child.tag_l = compose(f, child.tag_l)
            child.tag = compose(f, child.tag)
            child.tag_r = compose(f, child.tag_r)
            child.lo, child.hi = map_interval(f, child.lo, child.hi)
            if side == "left":
                node.tag_l = IDENTITY
            else:
                node.tag_r = IDENTITY
        return child

    def _update_node(self, node, i, j, f):
        self.visits += 1
        k, w = node.idx, node.half()
        if i <= k <= j:
            node.tag = compose(f, node.tag)
        # left subtree covers k-w .. k-1, right covers k+1 .. k+w
        for side, s, e in (("left", k - w, k - 1), ("right", k + 1, k + w)):
            a, b = max(i, s), min(j, e)
            if a > b:
                continue                      # range misses this subtree
            if a == s and b == e:             # whole subtree: tag it, O(1)
                if side == "left":
                    node.tag_l = compose(f, node.tag_l)
                else:
                    node.tag_r = compose(f, node.tag_r)
            else:                             # part of it: only when h > 0
                self._update_node(self._push(node, side), a, b, f)
        self._fix(node)

    def _query_node(self, node, i, j, t):
        """(min, max) over i..j inside node's subtree; t = ancestors' tags."""
        self.visits += 1
        k, w = node.idx, node.half()
        lo, hi = None, None

        def take(x, y):
            nonlocal lo, hi
            lo = x if lo is None else min(lo, x)
            hi = y if hi is None else max(hi, y)

        if i <= k <= j:
            v = compose(t, node.tag)[1]
            take(v, v)
        for side, s, e, tag in (("left", k - w, k - 1, node.tag_l),
                                ("right", k + 1, k + w, node.tag_r)):
            a, b = max(i, s), min(j, e)
            if a > b:
                continue
            child = getattr(node, side)
            ft = compose(t, tag)
            if (a == s and b == e) or child is None:
                # whole subtree, or an uncreated subtree whose values are all 0
                take(*map_interval(ft, *self._child_interval(child)))
            else:
                take(*self._query_node(child, a, b, ft))
        return lo, hi
