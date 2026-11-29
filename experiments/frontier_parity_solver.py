"""Exact counts for local Boolean rows and one global quadratic parity."""
from collections import Counter
from functools import reduce
from operator import or_


class Refused(ValueError):
    pass


def bits(v):
    while v:
        b = v & -v
        yield b.bit_length() - 1
        v ^= b


def value(row, x):
    # A monomial is a variable mask. Mask zero is the constant one.
    return sum(x & m == m for m in row) & 1


def count(order, local, Q, cap=None):
    n = len(order)
    if sorted(order) != list(range(n)):
        raise ValueError("invalid supplied order")
    local, Q = tuple(map(frozenset, local)), frozenset(Q)
    if any(type(m) is not int or m < 0 or m >> n or m.bit_count() > 2
           for row in (*local, Q) for m in row):
        raise ValueError("invalid monomial")

    pos = {x: t for t, x in enumerate(order)}
    last, incoming = [-1]*n, [0]*n
    closes = [[] for _ in order]
    contradiction = False
    for row in local:
        scope = tuple(bits(reduce(or_, row, 0)))
        if not scope:
            contradiction |= 0 in row
            continue
        t = max(pos[i] for i in scope)
        closes[t].append(row)
        for i in scope:
            last[i] = max(last[i], t)

    for m in Q:
        if m.bit_count() == 2:
            i, j = sorted(bits(m), key=pos.__getitem__)
            incoming[j] |= 1 << i
            last[i] = max(last[i], pos[j])
    live = [sum(1 << i for i in order[:t] if last[i] >= t)
            for t in range(n+1)]

    dp = {} if contradiction else {(0, int(0 in Q)): 1}
    if cap is not None and len(dp) > cap:
        raise Refused(0)
    sizes = [len(dp)]
    for t, j in enumerate(order):
        nxt = Counter()
        for (past, parity), ways in dp.items():
            delta = int((1 << j) in Q) ^ ((past & incoming[j]).bit_count() & 1)
            for b in (0, 1):
                x = past | (b << j)
                if any(value(row, x) for row in closes[t]):
                    continue
                key = x & live[t+1], parity ^ (b * delta)
                nxt[key] += ways
                if cap is not None and len(nxt) > cap:
                    raise Refused(t+1)
        dp = nxt
        sizes.append(len(dp))
    widths = [m.bit_count() for m in live]
    assert all(s <= 1 << (w+1) for s, w in zip(sizes, widths))
    return (dp.get((0,0), 0), dp.get((0,1), 0)), widths, sizes


def fixture(spec):
    # Each triple is (pair count, guarded, fixed selector).
    n, local, Q, order = 0, [], set(), []
    for r, guarded, y in spec:
        P, Z, W = (list(range(n+i*r, n+(i+1)*r)) for i in range(3))
        if guarded:
            b, u, v = range(n+3*r, n+3*r+3)
            order += [b, u, v]
            local += [{(1 << b) | (1 << u)} | ({1 << u} if y else set()),
                      {(1 << b) | (1 << v)}]
            Q.add((1 << u) | (1 << v))
        for p, z, w in zip(P, Z, W):
            order += [z, w, p]
            Q.add((1 << p) | (1 << z))
            if y:
                local.append({1 << z, 1 << w})
            if guarded:
                for g in (u, v):
                    local.append({(1 << z) | (1 << g)} | ({1 << z} if y else set()))
        n += 3*r + 3*guarded
    return local, Q, order


def analytic(spec):
    even, odd = 1, 0
    for r, guarded, y in spec:
        T = 2**r
        M = T + (T-1)*(T//2)
        O = T*T - M
        if not guarded:
            a, b = (M, O) if y else (T*M, T*O)
        elif y:
            a, b = 4*T, 0
        else:
            a, b = 2*T*M + 2*T*T, 2*T*O + T*T
        even, odd = even*a + odd*b, even*b + odd*a
    return even, odd


def brute(n, local, Q):
    counts = Counter(value(Q, x) for x in range(1 << n)
                     if all(not value(row, x) for row in local))
    return counts[0], counts[1]


if __name__ == "__main__":
    small = [
        [(1, False, 1), (1, True, 1)],
        [(1, True, 0), (2, False, 0)],
        [(1, True, 0), (1, True, 0)],
        [(2, True, 1), (2, False, 1)],
    ]
    for spec in small:
        local, Q, order = fixture(spec)
        known = brute(len(order), local, Q)
        exact, widths, sizes = count(order, local, Q, cap=16)
        assert exact == known == analytic(spec)
        assert count(list(range(len(order))), local, Q)[0] == known
        assert max(widths) <= 3
        print("small", len(order), exact, "width", max(widths), "peak", max(sizes))

    spec = [(64, False, 1), (32, True, 1), (32, True, 0), (12, False, 0)]
    local, Q, order = fixture(spec)
    exact, widths, sizes = count(order, local, Q, cap=16)
    assert exact == analytic(spec) and max(widths) == 3
    print("large", len(order), exact[0], "width", max(widths), "peak", max(sizes))
    try:
        count(list(range(len(order))), local, Q, cap=16)
    except Refused as error:
        assert error.args == (5,)
    else:
        raise AssertionError("expected blocked-order cap refusal")

    # A y=0 matching pair has no local rows.
    local, Q, order = fixture([(1, False, 0)])
    z = order[0]
    suffix = [sum(1 << j for j, take in zip(order[1:], (a,b)) if take)
              for a in (0,1) for b in (0,1)]
    endings = [sum(value(Q, x | (b << z)) == 0 for x in suffix) for b in (0,1)]
    assert endings == [4,2] and count(order, local, Q)[0][0] == 6
    assert 2*endings[0] == 8
    print("dropping z: postfix counts", endings, "exact 6, wrong 8")
