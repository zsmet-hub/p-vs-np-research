"""Exact affine-fiber restriction at one cut. Monomials are variable masks."""
from collections import Counter


def bits(v):
    while v:
        low = v & -v
        yield low.bit_length() - 1
        v ^= low


def substitute(row, forms):
    out = set()
    for monomial in row:
        term = {0}
        for i in bits(monomial):
            product = set()
            for x in term:
                for y in forms[i]:
                    product ^= {x | y}  # Boolean multiplication reduces squares.
            term = product
        out ^= term
    return frozenset(out)


def affine_rows(rows, n):
    pivots, affine = {}, []
    for row in rows:
        row = set(row)
        while quad := {m for m in row if m.bit_count() == 2}:
            pivot = max(quad)
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row = row ^ pivots[pivot]
        else:
            affine.append(sum(m or 1 << n for m in row))
    return affine


def echelon(rows, mask):
    pivots, kernel = {}, []
    for row in rows:
        while image := row & mask:
            j = image.bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
        else:
            if row:
                kernel.append(row)
    return pivots, kernel


def certify_suffix(rows, n, t, claim):
    if type(claim) is not int or not 0 <= claim < 1 << (n+1):
        raise ValueError("invalid affine claim mask")
    if claim & ((1 << t) - 1):
        raise ValueError("claim has prefix variables")
    A = affine_rows(rows, n)
    pivots, _ = echelon(A, (1 << (n+1)) - 1)
    while claim:
        j = claim.bit_length() - 1
        if j not in pivots:
            raise ValueError("unproved suffix equation")
        claim ^= pivots[j]


def holds(rows, x):
    return all(sum(m & x == m for m in row) % 2 == 0 for row in rows)


def count_cut(rows, n, t, project=True, cap=None):
    tail = (1 << n) - (1 << t)
    A = affine_rows(rows, n) if project else []
    pivots, prefix_rows = echelon(A, tail)
    free = tuple(j for j in range(t, n) if j not in pivots)
    groups, rejected = Counter(), 0
    for p in range(1 << t):
        fixed = p | (1 << n)
        if any((r & fixed).bit_count() % 2 for r in prefix_rows):
            rejected += 1
            continue
        forms = [{0} if p >> j & 1 else set() for j in range(t)]
        forms += [{1 << j} for j in range(t, n)]
        rhs = []
        for j, row in sorted(pivots.items()):
            value = (row & fixed).bit_count() % 2
            rhs.append(value)
            forms[j] = {0} if value else set()
            for i in bits(row & tail & ~(1 << j)):
                forms[j] ^= forms[i]
        residual = tuple(substitute(row, forms) for row in rows)
        if any(row == {0} for row in residual):
            rejected += 1
            continue
        key = tuple(rhs), residual
        groups[key] += 1
        if cap is not None and len(groups) > 1 << cap:
            raise ValueError("cut state cap exceeded")

    total = 0
    for (_, residual), ways in groups.items():
        roots = sum(holds(residual, sum(1 << j for i, j in enumerate(free) if z >> i & 1))
                    for z in range(1 << len(free)))
        total += ways * roots
    return total, len(groups), rejected


def rejects(message, operation):
    try:
        operation()
    except ValueError as error:
        assert message in str(error)
    else:
        raise AssertionError("expected rejection")


if __name__ == "__main__":
    r, n = 4, 8
    y, z0 = 1 << n, 1 << r
    exceptional = {(1 << i) | (1 << (i+r)) for i in range(r)}
    raw = [exceptional] + [{y | z0, y | (1 << (r+i))} for i in range(1, r)]
    raw[1] ^= raw[0]  # Recover one affine row by cancellation.
    data = [{1 << j} for j in range(n)]
    one = [substitute(row, data + [{0}]) for row in raw]
    zero = [substitute(row, data + [set()]) for row in raw]
    for i in range(1, r):
        certify_suffix(one, n, r, z0 | (1 << (r+i)))

    assert count_cut(one, n, r, project=False) == (24, 16, 0)
    assert count_cut(one, n, r, cap=1) == (24, 2, 0)
    assert sum(holds(one, x) for x in range(1 << n)) == 24
    rejects("state cap", lambda: count_cut(one, n, r, project=False, cap=1))
    assert all(count_cut(one, n, t, cap=1)[0] == 24 for t in range(n+1))

    # The selector=1 certificate is invalid at selector=0.
    rejects("unproved", lambda: certify_suffix(zero, n, r, z0 | (z0 << 1)))
    assert count_cut(zero, n, r)[0] == 136
    wrong = zero + [{z0, 1 << (r+i)} for i in range(1, r)]
    assert sum(holds(wrong, x) for x in range(1 << n)) == 24

    # Substituting z1=z0 into z0*z1 gives z0.
    assert substitute({3}, [{1}, {1}]) == {1}

    mixed = [{1, 4}, {2, 4}]  # p0=z and p1=z, after fixing a selector.
    assert count_cut(mixed, 3, 2) == (2, 2, 2)
    rejects("unproved", lambda: certify_suffix(mixed, 3, 2, 4))
    rejects("invalid affine", lambda: certify_suffix(mixed, 3, 2, -1))
    assert sum(holds(mixed + [{4}], x) for x in range(8)) == 1

    print("selector=1: 24 roots; cut states 16 -> 2")
    print("selector=0: 136 roots; unsound reuse would give 24")
    print("mixed: 2 roots; 2 prefixes rejected; false projection rejected")
