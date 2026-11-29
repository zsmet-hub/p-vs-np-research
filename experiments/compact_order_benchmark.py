"""Exact F2 extra-root benchmark. Use --fresh for the order experiment."""
import argparse
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
import json
from operator import xor
from time import perf_counter_ns


def parity(values):
    return reduce(xor, values, 0)


def family(d, k, sat):
    n, m = d + k, d + k + 20
    shadow = {j: 1 << (d + j // 2) for j in range(1, d, 2)}
    z = 1 << (d + len(shadow))
    edge = {p: z << (i + 1) for i, p in enumerate(combinations(range(k), 2))}
    target = edge[0, 1] ^ edge[0, 2]
    C = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        if j < d:
            v = (1 << j) ^ shadow.get(j, 0) ^ target
        elif i >= d:
            v = edge[i - d, j - d]
        else:
            v = z
            if i in shadow:
                if j == d:
                    v ^= 1 << i
                if j == d + 1:
                    v ^= shadow[i]
            if sat and i == 0 and j == d:
                v ^= edge[0, 1]
        assert 0 < v < (1 << m)
        C[i][j] = C[j][i] = v
    return C, m


def add(basis, v):
    while v:
        p = 1 << (v.bit_length() - 1)
        if p not in basis:
            basis[p] = v
            return
        v ^= basis[p]


def orders(d):
    for pos in (0, d // 2, d - 1):
        order = list(range(1, d))
        order.insert(pos, 0)
        yield order


def solve(C, order, indexed, full=False):
    n, d = len(C), len(order)
    size = 1 << (n - d)
    S = range(d, n)
    cross, quadratic = {}, {}
    if indexed:
        for i, j in product(range(d), S):
            add(cross, C[i][j])
    reducers = sorted(cross.items(), reverse=True)

    def project(v):
        for bit, row in reducers:
            if v & bit:
                v ^= row
        return v

    for i, j in combinations(S, 2):
        add(quadratic, C[i][j])

    options, buckets = [], {}

    def index(start, mask, chosen, v):
        option = (mask, chosen, v)
        options.append(option)
        if indexed:
            buckets.setdefault(project(v), []).append(option)
        for j in range(start, n):
            delta = parity(C[j][i] for i in chosen)
            index(j + 1, mask | (1 << j), chosen + (j,), v ^ delta)

    index(d, 0, (), 0)
    roots, work = [], Counter(setup_masks=len(options))

    def visit(t, mask, chosen, v):
        work["prefix_nodes"] += 1
        if t < d:
            if visit(t + 1, mask, chosen, v):
                return True
            j = order[t]
            delta = parity(C[j][i] for i in chosen)
            return visit(t + 1, mask | (1 << j), chosen + (j,), v ^ delta)

        work["blocks"] += 1
        pool = buckets.get(project(v), ()) if indexed else options
        if not pool:
            work["quotient_rejects"] += 1
            work["skipped"] += size
            return False
        linear = [parity(C[j][i] for i in chosen) for j in S]
        if v:
            basis = quadratic.copy()
            for row in linear:
                add(basis, row)
            residual = v
            while residual:
                row = basis.get(1 << (residual.bit_length() - 1))
                if row is None:
                    work["span_rejects"] += 1
                    work["skipped"] += size
                    return False
                residual ^= row
        work["skipped"] += size - len(pool)
        for y, variables, q in pool:
            work["suffix_visits"] += 1
            support = mask | y
            if support.bit_count() < 2:
                continue
            work["checks"] += 1
            if (v ^ q ^ parity(linear[j - d] for j in variables)) == 0:
                roots.append(support)
                if not full:
                    return True
        return False

    visit(0, 0, (), 0)
    if full or not roots:
        assert work["checks"] + work["skipped"] == (1 << n) - n - 1
    return roots, dict(work)


def rows(C, m):
    pairs = list(combinations(range(len(C)), 2))
    return [[(1 << i) | (1 << j) for i, j in pairs if C[i][j] >> r & 1]
            for r in range(m)]


def root(x, equations):
    return all(sum(x & term == term for term in row) % 2 == 0 for row in equations)


def validate():
    count = 0
    for d, k, sat in product((5, 7), (3, 4), (False, True)):
        C, m = family(d, k, sat)
        equations = rows(C, m)
        truth = {x for x in range(1 << (d + k))
                 if x.bit_count() >= 2 and root(x, equations)}
        assert bool(truth) == sat and all(x & 1 for x in truth)
        for order, indexed in product(orders(d), (False, True)):
            found, _ = solve(C, order, indexed, full=True)
            assert sorted(found) == sorted(truth)
            count += 1
    return count


def measure(grid):
    records = []
    for d, k, sat in product(grid, (4, 6), (False, True)):
        C, m = family(d, k, sat)
        equations = rows(C, m)
        n = d + k
        raw = b"".join(C[i][j].to_bytes((m + 7) // 8, "little")
                       for i, j in combinations(range(n), 2))
        dig = sha256(raw).hexdigest()
        for order in orders(d):
            methods = (True, False) if len(records) % 4 else (False, True)
            for indexed in methods:
                start = perf_counter_ns()
                found, work = solve(C, order, indexed)
                ns = perf_counter_ns() - start
                assert bool(found) == sat
                if sat:
                    assert found[0] & 1 and root(found[0], equations)
                    assert work["blocks"] > 1 << (d - order.index(0) - 1)
                else:
                    assert work["prefix_nodes"] == (1 << (d + 1)) - 1
                records.append(dict(d=d, k=k, m=m, sat=sat, order=order,
                                    indexed=indexed, sha256=dig, roots=found,
                                    ns=ns, work=work))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh", action="store_true")
    args = parser.parse_args()
    grid = (10, 14, 18) if args.fresh else (8, 12, 16)
    print(json.dumps(dict(oracle_checks=validate(), cases=measure(grid))))
