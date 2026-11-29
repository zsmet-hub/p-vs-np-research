def family(r, redundant):
    n = 3*r + (3 if redundant else 0)  # p, z, w, then b, u, v
    y = n
    E = [(i, r+i) for i in range(r)]
    rows = [[(r+i, y), (2*r+i, y)] for i in range(r)]
    if redundant:
        b, u, v = range(3*r, n)
        rows += [[(r+i, u), (r+i, y)] for i in range(r)]
        rows += [[(r+i, v), (r+i, y)] for i in range(r)]
        rows += [[(b, u), (u, y)], [(b, v)]]
        E.append((u, v))
    return n, tuple(frozenset((1 << i) | (1 << j) for i, j in row)
                    for row in rows + [E])


def restrict(rows, images):
    # None means zero. Mask 0 means the constant one.
    out = []
    for row in rows:
        terms = set()
        for m in row:
            low = m & -m
            u, v = images[low.bit_length()-1], images[m.bit_length()-1]
            if u is not None and v is not None:
                terms ^= {u | v}
        out.append(frozenset(terms))
    return tuple(out)


def row_space(rows):
    pivots = {}
    for row in rows:
        v = set(row)
        while v:
            p = max(v)
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    for p in sorted(pivots):
        for q in pivots:
            if q > p and p in pivots[q]:
                pivots[q] ^= pivots[p]
    return frozenset(map(frozenset, pivots.values()))


def affine_dim(rows):
    return len(row_space(rows)) - len(row_space(
        ({m for m in row if m.bit_count() == 2} for row in rows)))


def holds(rows, x):
    return all(sum(m & x == m for m in row) % 2 == 0 for row in rows)


def check(r, redundant):
    n, raw = family(r, redundant)
    guard = n - 3*r
    fixed_y = restrict(raw, [1 << i for i in range(n)] + [0])
    assert affine_dim(fixed_y) == r
    assert all(row and all(m.bit_count() == 2 for m in row) for row in raw)
    z = [1 << i for i in range(r)]
    remaining = [1 << i for i in range(r, r+guard)]
    tuples, spans, functions = set(), set(), set()
    for p in range(1 << r):
        prefix = [0 if p >> i & 1 else None for i in range(r)]
        residual = restrict(raw, prefix + z + z + remaining + [0])
        tuples.add(residual)
        spans.add(row_space(residual))

        projected = {q for q in range(1 << (r+guard)) if holds(residual, q)}
        actual = {s for s in range(1 << (2*r+guard))
                  if holds(raw, p | (s << r) | (1 << n))}
        mask = (1 << r) - 1
        assert actual == {(q & mask) | ((q & mask) << r) | ((q >> r) << (2*r))
                          for q in projected}
        assert 0 in actual
        functions.add(frozenset(actual))
        if redundant:
            cut = restrict(raw, prefix + [1 << i for i in range(2*r+guard)] + [0])
            assert affine_dim(cut) == r and affine_dim(residual) == 0
            assert len(actual) == 4
        else:
            assert len(actual) == 1 << (r if p == 0 else r-1)

    expected = 1 << r
    assert len(tuples) == len(spans) == expected
    assert len(functions) == (1 if redundant else expected)
    return len(tuples), len(spans), len(functions)


if __name__ == "__main__":
    for r in (2, 3, 4):
        print(r, "distinct continuations:", check(r, False))
        print(r, "equal continuations:", check(r, True))
