"""Exact supplied-order DP for affine rows, nonlinear rows and one parity."""
from functools import reduce
from itertools import combinations
from operator import or_, xor
from random import Random


class Refused(ValueError):
    pass


def bits(v):
    while v:
        b = v & -v
        yield b.bit_length() - 1
        v ^= b


def value(row, x):
    # Monomials are variable masks. Mask zero is the constant one.
    return sum(x & m == m for m in row) & 1


def chart(columns):
    entries, pivots = [], {}
    for v, p in columns:
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = len(entries)
                entries.append((v, p))
                break
            u, q = entries[pivots[j]]
            v, p = v ^ u, p ^ q
    return entries, pivots


def encode(v, C):
    entries, pivots = C
    mask = 0
    while v:
        j = pivots[v.bit_length() - 1]
        v ^= entries[j][0]
        mask ^= 1 << j
    return mask


def decode(mask, C):
    entries, _ = C
    signature = reduce(xor, (entries[i][0] for i in bits(mask)), 0)
    representative = reduce(xor, (entries[i][1] for i in bits(mask)), 0)
    return signature, representative


def count(order, local, Q, cap=None):
    n = len(order)
    if sorted(order) != list(range(n)):
        raise ValueError("invalid supplied order")
    local, Q = tuple(map(frozenset, local)), frozenset(Q)
    if any(type(m) is not int or m < 0 or m >> n or m.bit_count() > 2
           for row in (*local, Q) for m in row):
        raise ValueError("invalid monomial")
    pos = {j: t for t, j in enumerate(order)}
    affine, closes = [], [[] for _ in order]
    last, contradiction = [-1] * n, False
    for row in local:
        scope = tuple(bits(reduce(or_, row, 0)))
        if not scope:
            contradiction |= 0 in row
            continue
        end = max(pos[i] for i in scope)
        if any(m.bit_count() == 2 for m in row):
            closes[end].append(row)
            for i in scope:
                last[i] = max(last[i], end)
        else:
            affine.append((scope, end, 0 in row))

    m = len(affine)
    cols, aff_close, rhs = [0] * n, [0] * n, 0
    for r, (scope, end, const) in enumerate(affine):
        bit = 1 << r
        aff_close[end] |= bit
        rhs |= bit if const else 0
        for i in scope:
            cols[i] |= bit
    for term in Q:
        if term.bit_count() == 2:
            i, j = sorted(bits(term), key=pos.__getitem__)
            cols[i] |= 1 << (m+j)

    live = [sum(1 << i for i in order[:t] if last[i] >= t)
            for t in range(n+1)]
    active = [sum(1 << r for r, (_, end, _) in enumerate(affine) if end >= t)
              | sum(1 << (m+j) for j in order[t:]) for t in range(n+1)]

    def make_chart(t):
        return chart((cols[i] & active[t], 1 << i) for i in order[:t])

    def signature(prefix, t):
        return reduce(xor, (cols[i] for i in bits(prefix)), 0) & active[t]

    dp = {} if contradiction else {(0, 0, int(0 in Q)): (1, 0)}
    if cap is not None and len(dp) > cap:
        raise Refused(0)
    C = make_chart(0)
    sizes, ranks = [len(dp)], [0]
    for t, j in enumerate(order):
        nxt, cache = {}, {}
        child = make_chart(t+1)
        for (raw, code, parity), (ways, actual) in dp.items():
            if code not in cache:
                cache[code] = decode(code, C)
            sig, rep = cache[code]
            delta = ((sig >> (m+j)) & 1) ^ int((1 << j) in Q)
            for b in (0, 1):
                bit = b << j
                extended = sig ^ (cols[j] if b else 0)
                if (extended ^ rhs) & aff_close[t]:
                    continue
                x = raw | bit
                if any(value(row, x) for row in closes[t]):
                    continue
                future = signature(rep | bit, t+1)
                assert future == extended & active[t+1]
                key = x & live[t+1], encode(future, child), parity ^ (b * delta)
                total, witness = nxt.get(key, (0, actual | bit))
                nxt[key] = total + ways, witness
                if cap is not None and len(nxt) > cap:
                    raise Refused(t+1)
        dp, C = nxt, child
        sizes.append(len(dp))
        ranks.append(len(C[0]))
        assert sizes[-1] <= 1 << (ranks[-1] + live[t+1].bit_count() + 1)
    roots, witness = dp.get((0, 0, 0), (0, None))
    return roots, witness, ranks, [v.bit_count() for v in live], sizes


def good(local, Q, x):
    return not value(Q, x) and all(not value(row, x) for row in local)


def check(order, local, Q):
    roots, witness, *_ = count(order, local, Q)
    assert roots == sum(good(local, Q, x) for x in range(1 << len(order)))
    assert (witness is None) == (roots == 0)
    assert witness is None or good(local, Q, witness)
    return roots


if __name__ == "__main__":
    r = 64
    order = list(range(2*r))
    local = [{1 << i for i in range(r+1)}]
    Q = {(1 << i) | (1 << j) for i in range(r) for j in range(r, 2*r)}
    roots, witness, ranks, retained, sizes = count(order, local, Q, cap=3)
    assert roots == 3*2**(2*r-3) and good(local, Q, witness)
    assert max(ranks) == ranks[r] == 1 and max(retained) == 0
    assert sizes[r] == 2 and max(sizes) == 3
    print("rank-one, 128 variables:", roots, "roots, peak", max(sizes))

    # a+s=0, (h+s)(1+v)=0, Q=g*t+d. Read a,g,h,d first.
    a,g,h,d,s,t,v = (1 << i for i in range(7))
    local = [{a,s}, {h,s,h|v,s|v}]
    Q = {g|t,d}
    completions = [sum(good(local,Q,p | (z << 4)) for z in range(8))
                   for p in (0,a,g,h,d)]
    assert completions == [4,2,2,2,0]
    print("mixed:", check(list(range(7)),local,Q), "roots; continuations", completions)
    assert check([0,1,2], [{0,1}], {6}) == 3  # Every witness has x0=1.

    rng = Random(611075)
    for n in range(2,8):
        linear = [0]+[1 << i for i in range(n)]
        pairs = [(1 << i)|(1 << j) for i,j in combinations(range(n),2)]
        for _ in range(12):
            order = rng.sample(range(n),n)
            local = [{m for m in linear if rng.random() < .3},
                     {m for m in linear+pairs if rng.random() < .2}]
            Q = {m for m in linear+pairs if rng.random() < .25}
            check(order,local,Q)
            check(order[::-1],local,Q)
    print("144 seeded brute-force order checks, including witnesses")
