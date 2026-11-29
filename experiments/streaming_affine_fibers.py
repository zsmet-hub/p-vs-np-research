"""Exact streaming count for one fixed selector support, in data order."""
from collections import Counter
from functools import reduce
from itertools import combinations, product
from operator import xor


class CapExceeded(ValueError):
    def __init__(self, cut, cap):
        self.cut = cut
        super().__init__(f"state cap {cap} exceeded at cut {cut}")


def bits(v):
    while v:
        low = v & -v
        yield low.bit_length() - 1
        v ^= low


def monomials(n):
    return [1 << i for i in range(n)] + [0] + [
        (1 << i) | (1 << j) for i, j in combinations(range(n), 2)
    ]


def affine(rows, n):
    # A row is a set of monomial masks. Mask 0 is the constant 1.
    index = {m: i for i, m in enumerate(monomials(n))}
    packed = [sum(1 << index[m] for m in row) for row in rows]
    pivots, verified = {}, []
    for i, value in enumerate(packed):
        witness = 1 << i
        while value:
            j = value.bit_length() - 1
            if j not in pivots:
                pivots[j] = value, witness
                if j <= n:
                    if value != reduce(xor, (packed[r] for r in bits(witness)), 0):
                        raise ValueError("invalid affine witness")
                    verified.append(value)
                break
            other, proof = pivots[j]
            value, witness = value ^ other, witness ^ proof
    return verified


def fiber(A, n, t):
    # Compile elimination in the suffix columns, with row-combination masks.
    tail = (1 << n) - (1 << t)
    pivots, consistency = {}, []
    for i, row in enumerate(A):
        v, proof = row & tail, 1 << i
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = v, proof
                break
            other, witness = pivots[j]
            v, proof = v ^ other, proof ^ witness
        else:
            consistency.append(proof)

    free = [i for i in range(t, n) if i not in pivots]
    ordered = sorted(pivots.items())

    def parameterize(rhs):
        if any((p & rhs).bit_count() % 2 for p in consistency):
            return None
        forms = {i: {1 << i} for i in free}
        for j, (v, p) in ordered:
            f = {0} if (p & rhs).bit_count() % 2 else set()
            for i in bits(v ^ (1 << j)):
                f ^= forms[i]
            forms[j] = f
        return forms

    return parameterize


def substitute(row, forms):
    out = set()
    for m in row:
        term = {0}
        for i in bits(m):
            new = set()
            for a in term:
                for b in forms[i]:
                    new ^= {a | b}  # Boolean products absorb squares.
            term = new
        out ^= term
    return frozenset(out)


def layers(rows, n, cap=None, project=True):
    rows = tuple(map(frozenset, rows))
    if type(n) is not int or n < 0 or (cap is not None and (type(cap) is not int or cap < 0)):
        raise ValueError("invalid size or cap")
    if any(type(m) is not int or m < 0 or m >> n or m.bit_count() > 2
           for row in rows for m in row):
        raise ValueError("invalid monomial mask")
    A = affine(rows, n) if project else []
    rhs = sum((row >> n & 1) << i for i, row in enumerate(A))
    cols = [sum((row >> j & 1) << i for i, row in enumerate(A)) for j in range(n)]

    def put(dp, t, s, polynomials, forms, ways):
        if forms is None:
            return
        P = tuple(substitute(row, forms) for row in polynomials)
        if any(row == {0} for row in P):
            return
        dp[s, P] += ways
        if cap is not None and len(dp) > cap:
            raise CapExceeded(t, cap)

    dp = Counter()
    put(dp, 0, rhs, rows, fiber(A, n, 0)(rhs), 1)
    yield dp
    for j, col in enumerate(cols):
        nxt = Counter()
        if dp:
            child = fiber(A, n, j+1)
            for (s, P), ways in dp.items():
                for b in (0, 1):
                    s1 = s ^ (col if b else 0)
                    forms = child(s1)
                    if forms is not None:
                        forms[j] = {0} if b else set()
                        put(nxt, j+1, s1, P, forms, ways)
        dp = nxt
        yield dp


def count(rows, n, cap=None, project=True):
    sizes = []
    for dp in layers(rows, n, cap, project):
        sizes.append(len(dp))
    return sum(dp.values()), sizes


def direct_layer(rows, n, t, A):
    """Test oracle: reconstruct the same keys directly from explicit prefixes."""
    parameterize = fiber(A, n, t)
    out = Counter()
    for p in range(1 << t):
        rhs = sum(((row & (p | 1 << n)).bit_count() % 2) << j for j, row in enumerate(A))
        forms = parameterize(rhs)
        if forms is None:
            continue
        forms.update({j: {0} if p >> j & 1 else set() for j in range(t)})
        P = tuple(substitute(row, forms) for row in rows)
        if not any(row == {0} for row in P):
            out[rhs, P] += 1
    return out


def row_spaces(d):
    for k in range(d+1):
        for pivots in combinations(range(d), k):
            choices = []
            for p in pivots:
                free = [j for j in range(p) if j not in pivots]
                choices.append([(1 << p) | sum(1 << j for i, j in enumerate(free) if v >> i & 1)
                                for v in range(1 << len(free))])
            yield from product(*choices)


def validate():
    cases, cuts = 0, 0
    for n in range(4):
        M = monomials(n)
        for W in row_spaces(len(M)):
            rows = [frozenset(M[i] for i in bits(row)) for row in W]
            truth = sum(all(sum(m & x == m for m in row) % 2 == 0 for row in rows)
                        for x in range(1 << n))
            states = list(layers(rows, n))
            assert len(states) == n+1 and sum(states[-1].values()) == truth
            A = affine(rows, n)
            for t, dp in enumerate(states):
                assert dp == direct_layer(rows, n, t, A)
                cuts += 1
            cases += 1
    return cases, cuts


def long_fixture(r):
    n = 2*r
    y, z0 = 1 << n, 1 << r
    E = {(1 << i) | (1 << (r+i)) for i in range(r)}
    raw = [E] + [{y | z0, y | (1 << (r+i))} for i in range(1, r)]
    raw[1] ^= E
    fixed_y = {i: {1 << i} for i in range(n)}
    fixed_y[n] = {0}
    return [substitute(row, fixed_y) for row in raw]


if __name__ == "__main__":
    assert validate() == (29286, 117061)
    print("29,286 exhaustive spaces; 117,061 verified frontiers")
    _, middle, _ = layers([{1, 2}], 2)
    assert len(middle) == 2 and len({P for s, P in middle}) == 1
    r = 128
    rows = long_fixture(r)
    roots, sizes = count(rows, 2*r, cap=2)
    assert roots == 3*2**(r-1) and len(sizes) == 2*r+1 and max(sizes) == 2
    print("256 cuts, peak two states, exact roots =", roots)
    for cap, project, cut in ((1, True, 1), (2, False, 2)):
        try:
            count(rows, 2*r, cap, project)
        except CapExceeded as e:
            assert e.cut == cut
            print(e)
        else:
            raise AssertionError("expected cap refusal")
