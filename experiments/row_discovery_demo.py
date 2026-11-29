"""Fixed-order discovery and exact frontier rank checks over F2."""
from itertools import combinations, product
import json


def add(B, v):
    while v:
        p = v.bit_length() - 1
        if p not in B:
            B[p] = v
            return True
        v ^= B[p]
    return False


def basis(rows):
    B = {}
    for r in rows:
        add(B, r)
    return list(B.values())


def space(rows):
    V = [0]
    for r in basis(rows):
        V += [v ^ r for v in V]
    return V


def kernel(rows, f, target=()):
    B = {v.bit_length() - 1: (v, 0) for v in basis(target)}
    result = []
    for r in rows:
        v = f(r)
        while v:
            p = v.bit_length() - 1
            if p not in B:
                B[p] = v, r
                break
            w, s = B[p]
            v, r = v ^ w, r ^ s
        else:
            if r:
                result.append(r)
    return result


class Layout:
    def __init__(self, n, a):
        self.n, self.a = n, a
        self.pairs = tuple(combinations(range(n), 2))
        self.bit = {e: 1 << p for p, e in enumerate(self.pairs)}
        self.limit = 1 << len(self.pairs)
        self.data = [0] * a
        self.cross = [0] * a
        self.selector = 0
        for (i, j), bit in self.bit.items():
            if j < a:
                self.data[j] |= bit
            elif i < a:
                self.cross[i] |= bit
            else:
                self.selector |= bit

    def edges(self, r):
        if not isinstance(r, int) or not 0 <= r < self.limit:
            raise ValueError("invalid row coordinates")
        return [e for e, bit in self.bit.items() if r & bit]

    def tag(self, r):
        edges = self.edges(r)
        heads = {j for i, j in edges if j < self.a}
        if not heads:
            return -1
        if len(heads) == 1:
            j, = heads
            if not r & ~(self.data[j] | self.cross[j] | self.selector):
                return j
        raise ValueError("illegal head row")

    def support(self, rows):
        V = set(space(rows))
        Y = range(self.a, self.n)
        for k in range(len(Y) + 1):
            for S in combinations(Y, k):
                if all(self.bit[e] not in V for e in combinations(S, 2)):
                    yield S

    def cross_value(self, r, S):
        v = 0
        for i, j in self.edges(r):
            if i < self.a and j in S:
                v ^= 1 << i
        return v

    def head_value(self, r, t):
        return sum(1 << i for i, j in self.edges(r) if i < t <= j < self.a)

    def profile(self, rows, S):
        heads, terminal = [], []
        for r in rows:
            j = self.tag(r)
            if j < 0:
                terminal.append(self.cross_value(r, S))
            else:
                heads.append((j, r))
        return tuple(len(basis([self.head_value(r, t) for j, r in heads if j >= t]
                               + [v & ((1 << t) - 1) for v in terminal]))
                     for t in range(self.a + 1))


class Certificate:
    def __init__(self, L, rows):
        self.L = L
        for r in rows:
            L.edges(r)
        self.W = basis(rows)
        self.T = kernel(self.W, lambda r: r & sum(L.data))
        self.H, self.U, self.absorbed = [], [], []
        absorbable = {}
        for j, q in enumerate(L.data):
            mask = q | L.cross[j] | L.selector
            intersection = kernel(self.W, lambda r: r & ~mask)
            pivots = {}
            lifts = [h for h in intersection if add(pivots, h & q)]
            self.H += lifts
            if lifts:
                local = kernel(intersection, lambda r: r & q)
                for u in local:
                    if add(absorbable, u):
                        self.U.append(u)
                        self.absorbed.append(lifts[0] ^ u)
        if len(self.T) + len(self.H) != len(self.W):
            raise ValueError("legal intersections do not span W")

    def check(self, rows):
        for r in rows:
            self.L.tag(r)
        if len(basis(rows)) != len(self.W) or len(basis(self.W + rows)) != len(self.W):
            raise ValueError("row span mismatch")

    def head_space(self, t):
        return basis(self.L.head_value(h, t) for h in self.H)

    def minimum(self, S):
        B = {}
        for u in self.U:
            add(B, u)
        section = []
        for t in reversed(range(self.L.a + 1)):
            mask = (1 << t) - 1
            values = lambda r: self.L.cross_value(r, S) & mask
            eligible = kernel(self.T, values, self.head_space(t))
            section.extend(r for r in eligible if add(B, r))
        rows = self.H + self.absorbed + section
        self.check(rows)
        return rows, section


def rejected(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("malformed certificate or space accepted")


def examples():
    L = Layout(4, 3)
    e = L.bit
    f, g, t = e[0, 1], e[0, 2] ^ e[1, 2] ^ e[2, 3], e[0, 3]
    u = e[1, 3]
    M = Certificate(L, [f ^ g, g ^ t, t, u])
    M.check([f, g, t, u, 0, t])
    for bad in ([f, g, t], [f ^ g, g, t, u], [f, g, t, u, e[2, 3]], [-1], [L.limit]):
        rejected(lambda: M.check(bad))
    rejected(lambda: Certificate(Layout(3, 3), [3]))
    assert L.profile(M.H + M.absorbed + [t], (3,)) == (0, 1, 2, 1)
    assert L.profile(M.minimum((3,))[0], (3,)) == (0, 1, 1, 1)

    L = Layout(3, 2)
    e = L.bit
    h, p, q = e[0, 1], e[0, 2], e[1, 2]
    assert L.profile([h, q], (2,)) == (0, 1, 1)
    assert L.profile([h, h ^ q], (2,)) == (0, 1, 0)
    assert L.profile([h, p, q], (2,)) == (0, 1, 2)
    assert L.profile([h, p, h ^ q], (2,)) == (0, 1, 1)

    L = Layout(5, 2)
    e = L.bit
    h, u = e[0, 1], e[1, 2] ^ e[1, 3] ^ e[1, 4]
    p, q = e[0, 2] ^ e[0, 3], e[0, 4] ^ e[1, 3]
    M = Certificate(L, [h, u, p, q] + [e[pair] for pair in combinations(range(2, 5), 2)])
    supports = list(L.support(M.W))
    per_selector = [max(L.profile(M.minimum(S)[0], S)) for S in supports]
    scores = []
    for v, w in product(space(M.U), repeat=2):
        rows = M.H + M.absorbed + [p ^ v, q ^ w]
        M.check(rows)
        scores.append(max(max(L.profile(rows, S)) for S in supports))
    assert per_selector == [1] * 4 and len(scores) == 256 and min(scores) == 2
    return dict(checker_rejections=6, per_selector_peaks=per_selector,
                common_peak=min(scores), sections=len(scores))


if __name__ == "__main__":
    print(json.dumps(examples(), indent=2))

