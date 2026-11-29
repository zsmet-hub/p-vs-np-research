"""Tiny full-row lookahead checks for the two-bank barrier."""
from collections import Counter
from itertools import combinations, product
import json

from compact_order_benchmark import parity, root, rows
from early_prefix_benchmark import extend, member


def family(a, r, sat):
    d, n = a + 2 * (r + 1), a + 2 * (r + 1) + 2
    shadow = {j: 1 << (a + j // 2) for j in range(1, a, 2)}
    marker = 1 << (a + len(shadow))
    edge = {p: marker << (i + 1)
            for i, p in enumerate(combinations(range(a, n), 2))}
    split = a + r + 1
    C = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        if j < a:
            v = (1 << j) ^ shadow.get(j, 0)
        elif i >= a:
            v = edge[i, j]
        else:
            v = marker
            if i in shadow:
                if j < split:
                    v ^= 1 << i
                elif j < d:
                    v ^= shadow[i]
            if sat and (i, j) == (0, a):
                v ^= edge[a, split]
        C[i][j] = C[j][i] = v
    return C, d, a + len(shadow) + 1 + len(edge)


def subsets(items):
    for size in range(len(items) + 1):
        yield from combinations(items, size)


def value(C, selected):
    return parity(C[i][j] for i, j in combinations(selected, 2))


def permits(C, fixed, relaxed, exact):
    basis = extend({}, (C[i][j] for i, j in combinations(relaxed, 2)))
    for picked in subsets(exact):
        selected = fixed + picked
        linear = (parity(C[i][j] for i in selected) for j in relaxed)
        if member(value(C, selected), extend(basis, linear)):
            return True
    return False


def search(C, a, d, r):
    S = tuple(range(d, len(C)))
    found, live, work = [], set(), Counter()

    def visit(t, fixed):
        work["prefix_nodes"] += 1
        if t == d:
            for y in subsets(S):
                selected = fixed + y
                if len(selected) >= 2 and not value(C, selected):
                    found.append(sum(1 << i for i in selected))
            return
        U = tuple(range(t, d))
        for J in combinations(U, min(r, len(U))):
            relaxed = tuple(u for u in U if u not in J)
            work["local_tests"] += 1
            if not permits(C, fixed, relaxed, J + S):
                work["prunes"] += 1
                return
        if t == a:
            live.add(sum(1 << i for i in fixed))
        visit(t + 1, fixed)
        visit(t + 1, fixed + (t,))

    visit(0, ())
    return sorted(found), live, dict(work)


def verify():
    records = []
    for a, r, sat in product((2, 4), (1, 2), (False, True)):
        C, d, m = family(a, r, sat)
        eq = rows(C, m)
        truth = [x for x in range(1 << len(C)) if x.bit_count() >= 2 and root(x, eq)]
        found, live, work = search(C, a, d, r)
        assert found == truth and bool(found) == sat
        designated = {sum(3 << i for i in picked)
                      for picked in subsets(tuple(range(0, a, 2)))}
        if not sat:
            assert designated <= live
        records.append(dict(a=a, d=d, budget=r, sat=sat, roots=found,
                            live_at_a=len(live), designated_live=len(designated & live), **work))
    return records


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
