"""Standalone fixture for two fixed orders and both selector supports."""
from collections import Counter
from itertools import product


class Refused(ValueError):
    pass


def bits(v):
    while v:
        low = v & -v
        yield low.bit_length() - 1
        v ^= low


def substitute(row, forms):
    out = set()
    for m in row:
        term = {0}
        for i in bits(m):
            nxt = set()
            for a in term:
                for b in forms[i]:
                    nxt ^= {a | b}
            term = nxt
        out ^= term
    return frozenset(out)


def fixture(r, guarded):
    n = 3*r + 3*guarded
    y = n
    E = [(i, r+i) for i in range(r)]
    rows = [[(r+i, y), (2*r+i, y)] for i in range(r)]
    if guarded:
        b, u, v = range(3*r, n)
        rows += [[(r+i, u), (r+i, y)] for i in range(r)]
        rows += [[(r+i, v), (r+i, y)] for i in range(r)]
        rows += [[(b, u), (u, y)], [(b, v)]]
        E.append((u, v))
    raw = [{(1 << i) | (1 << j) for i, j in row} for row in rows + [E]]
    order = list(range(3*r, n)) + [j for i in range(r) for j in (r+i, 2*r+i, i)]
    return n, raw, order


def fixed(raw, order, y):
    forms = {j: {1 << i} for i, j in enumerate(order)}
    forms[len(order)] = {0} if y else set()
    return tuple(substitute(row, forms) for row in raw)


def count(rows, n, cap=None):
    # The quadratic supports are pairwise disjoint here, so all affine
    # consequences come from the explicit affine rows.
    pairs, used = [], set()
    for row in rows:
        quad = {m for m in row if m.bit_count() == 2}
        if quad:
            assert used.isdisjoint(quad)
            used |= quad
        elif row:
            assert len(row) == 2 and all(m.bit_count() == 1 for m in row)
            pairs.append(tuple(sorted(m.bit_length()-1 for m in row)))
    cols = [0] * n
    for i, (j, k) in enumerate(pairs):
        assert not cols[j] and not cols[k]
        cols[j] = cols[k] = 1 << i

    def fiber(t, s):
        F = {j: {1 << j} for j in range(t, n)}
        for i, (j, k) in enumerate(pairs):
            c = {0} if s >> i & 1 else set()
            if t <= j:
                F[k] = F[j] ^ c
            elif t <= k:
                F[k] = c
            elif c:
                return None
        return F

    def put(dp, t, s, P, F, ways):
        P = tuple(substitute(row, F) for row in P)
        if any(row == {0} for row in P):
            return
        dp[s, P] += ways
        if cap is not None and len(dp) > cap:
            raise Refused(t)

    dp = Counter()
    put(dp, 0, 0, rows, fiber(0, 0), 1)
    sizes = [len(dp)]
    for t in range(n):
        nxt = Counter()
        for (s, P), ways in dp.items():
            for bit in (0, 1):
                s1 = s ^ (cols[t] if bit else 0)
                F = fiber(t+1, s1)
                if F is not None:
                    F[t] = {0} if bit else set()
                    put(nxt, t+1, s1, P, F, ways)
        dp = nxt
        sizes.append(len(dp))
    return sum(dp.values()), sizes


def expected(r, guarded, y):
    M = 2**r + (2**r-1)*2**(r-1)
    i = min(r, 3) - 1
    if not guarded:
        return M * (1 if y else 2**r), (2,3,4)[i]
    return (4*2**r, 3) if y else (2**(r+1)*(M+2**r), (4,5,7)[i])


def refusal(rows, n, cap):
    try:
        count(rows, n, cap)
    except Refused as error:
        return error.args[0]
    raise AssertionError("expected cap refusal")


if __name__ == "__main__":
    for r, guarded, y in product((1,2,3,4), (False,True), (1,0)):
        n, raw, order = fixture(r, guarded)
        left, blocked = count(fixed(raw, range(n), y), n)
        right, mixed = count(fixed(raw, order, y), n)
        oracle = sum(all(sum(m & (x | (y << n)) == m for m in row) % 2 == 0
                         for row in raw) for x in range(1 << n))
        roots, peak = expected(r, guarded, y)
        assert left == right == oracle == roots
        assert blocked[r] == 2**r and max(mixed) == peak
        print("small", r, guarded, y, roots, blocked[r], peak)

    for guarded, y in product((False,True), (1,0)):
        r = 64
        n, raw, order = fixture(r, guarded)
        roots, peak = expected(r, guarded, y)
        mixed = fixed(raw, order, y)
        assert count(mixed, n, peak)[0] == roots
        assert refusal(fixed(raw, range(n), y), n, 512) == 10
        cut = refusal(mixed, n, peak-1)
        assert cut == ((2 if y else 7) if guarded else 4)
        print("large", guarded, y, "peak", peak, "tight refusal cut", cut)
