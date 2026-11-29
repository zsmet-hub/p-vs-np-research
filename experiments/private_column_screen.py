"""Exact bad incidence via multiplier-variable elimination."""
from itertools import combinations, product
from random import Random


def local(scope, rows, bits, prefix, col):
    # Rows are packed affine functions: bit 0 constant, then local coefficients.
    table = []
    for mask in range(1 << len(scope)):
        a = 0
        for i, row in enumerate(rows):
            if mask >> i & 1:
                a ^= row
        rhs, free = a & 1, 0
        for j in range(bits):
            b = prefix.get((col, j))
            if b is None:
                free += 1
            else:
                rhs ^= b & ((a >> (j+1)) & 1)
                a &= ~(1 << (j+1))
        table.append((1 << (free-1)) if a >> 1 else (0 if rhs else 1 << free))
    return scope, table


def partition(m, columns, order, prefix):
    factors = [local(*column, prefix, j) for j, column in enumerate(columns)]
    for v in order:
        used = [(s, t) for s, t in factors if v in s]
        factors = [(s, t) for s, t in factors if v not in s]
        scope = tuple(sorted({u for s, _ in used for u in s if u != v}))
        pos = {a: b for b, a in enumerate(scope)}
        table = []
        for mask in range(1 << len(scope)):
            total = 0
            for b in (0, 1):
                value = 1
                for s, t in used:
                    idx = sum((b if u == v else ((mask >> pos[u]) & 1)) << j
                              for j, u in enumerate(s))
                    value *= t[idx]
                total += value
            table.append(total)
        factors.append((scope, table))
    assert not any(s for s, _ in factors) and len(order) == m
    out = 1
    for _, t in factors:
        out *= t[0]
    return out


def specialize(m, columns, order):
    coords = [(j, i) for j, (_, _, d) in enumerate(columns) for i in range(d)]
    prefix = {}
    if partition(m, columns, order, prefix) >= 1 << (len(coords)+1):
        return None
    for i, coord in enumerate(coords):
        prefix[coord] = 0
        if partition(m, columns, order, prefix) >= 1 << (len(coords)-i):
            prefix[coord] = 1
    return prefix


def output_column(column, prefix, j):
    scope, rows, d = column
    mask = 1 + sum(prefix[j, i] << (i+1) for i in range(d))
    return sum(((mask & a).bit_count() & 1) << v for v, a in zip(scope, rows))


def direct(m, columns, prefix):
    free = [(j, i) for j, (_, _, d) in enumerate(columns)
            for i in range(d) if (j, i) not in prefix]
    total = 0
    for bits in product((0, 1), repeat=len(free)):
        x = prefix | dict(zip(free, bits))
        vecs = [output_column(c, x, j) for j, c in enumerate(columns)]
        for lam in range(1 << m):
            total += all((lam & v).bit_count() % 2 == 0 for v in vecs)
    return total


def graph_columns(edges, repetitions):
    return [(e, (3, 2), 1) for e in edges for _ in range(repetitions)]


def exact_is_from_digits(total, n, edgecount):
    B = 1 << (n+1)
    answer = 0
    for _ in range(edgecount + 1):
        total, digit = divmod(total, B)
        answer += digit
    assert total == 0
    return answer


def main():
    rng = Random(40721)
    for _ in range(160):
        m = rng.randrange(1, 7)
        Cs = []
        for _ in range(rng.randrange(5)):
            d = rng.randrange(3)
            s = tuple(sorted(rng.sample(range(m), rng.randrange(min(m, 3)+1))))
            Cs.append((s, tuple(rng.randrange(1 << (d+1)) for _ in s), d))
        p = {(j, i): rng.randrange(2) for j, (_, _, d) in enumerate(Cs)
             for i in range(d) if rng.randrange(2)}
        order = rng.sample(range(m), m)
        assert partition(m, Cs, order, p) == direct(m, Cs, p)
        s = specialize(m, Cs, order)
        if s is not None:
            assert direct(m, Cs, s) == 1
    fixtures = 0
    for n in range(1, 7):
        for _ in range(20):
            es = [e for e in combinations(range(n), 2) if rng.randrange(2)]
            Cs = graph_columns(es, n+1)
            N = partition(n, Cs, list(range(n)), {})
            expected = sum(all(not (lam >> i & lam >> j & 1) for i, j in es)
                           for lam in range(1 << n))
            assert exact_is_from_digits(N, n, len(es)) == expected
            if len({v for edge in es for v in edge}) == n:
                assert N < (1 << ((n+1)*len(es)+1))
            fixtures += 1
    m = 40
    Cs = [((v,), (2,), 1) for v in range(m) for _ in range(6)]
    Cs += [((i, i+1), (3, 2), 1) for i in range(m-1)]
    x = specialize(m, Cs, range(m))
    assert x is not None
    assert partition(m, Cs, range(m), x) == 1
    pivots = {}
    for j, c in enumerate(Cs):
        v = output_column(c, x, j)
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    assert len(pivots) == m
    print(f"160 direct partition comparisons, {fixtures} graph digit reductions; "
          f"width-one path screen found full rank with {m} rows and {len(x)} private bits")


if __name__ == "__main__":
    main()
