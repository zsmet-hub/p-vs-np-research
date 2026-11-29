"""Compare exact late images with span images on the same traversal."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from random import Random
from time import perf_counter_ns

from compact_order_benchmark import add, family, parity, root, rows


def extend(basis, vectors):
    result = basis.copy()
    for v in vectors:
        add(result, v)
    return result


def pivots(basis):
    return sorted(basis.items(), reverse=True)


def project(v, reducers):
    for bit, row in reducers:
        if v & bit:
            v ^= row
    return v


def member(v, basis):
    while v:
        row = basis.get(1 << (v.bit_length() - 1))
        if row is None:
            return False
        v ^= row
    return True


def search(C, d, early, full=False, exact_tail=False):
    n = len(C)
    S = range(d, n)
    cross = extend({}, (C[i][j] for i, j in product(range(d), S)))
    reduce_cross = pivots(cross)
    suffix = extend({}, (C[i][j] for i, j in combinations(S, 2)))
    buckets = {}

    def index(start, mask, selected, v):
        key = project(v, reduce_cross)
        buckets.setdefault(key, []).append((mask, selected, v))
        for j in range(start, n):
            delta = parity(C[i][j] for i in selected)
            index(j + 1, mask | (1 << j), selected + (j,), v ^ delta)

    index(d, 0, (), 0)
    work = Counter(cross_rank=len(cross), suffix_masks=1 << len(S),
                   image_keys=len(buckets))
    if early:
        image = tuple(b for b in buckets if b)
        image_span = tuple(extend({}, image).values())
        projected = [[project(C[i][j], reduce_cross) for j in range(i + 1, d)]
                     for i in range(d)]
        future = [{} for _ in range(d + 1)]
        for t in reversed(range(d)):
            future[t] = extend(future[t + 1], projected[t])
        work["future_entries"] = sum(map(len, future))
        work["future_inputs"] = d * (d - 1) // 2

    def reject(t, pv, pl):
        work["early_tests"] += 1
        if exact_tail and len(pl) <= 2:
            values = (0, pl[0])
            if len(pl) == 2:
                a, b = pl
                values = (0, a, b, a ^ b ^ projected[t][0])
            work["tail_tests"] += 1
            for value in values:
                work["tail_probes"] += 1
                if pv ^ value in buckets:
                    return False
            work["tail_rejects"] += 1
            return True
        work["linear_inputs"] += len(pl)
        W = extend(future[t], pl)
        if member(pv, W):
            return False
        work["merged_inputs"] += len(image_span)
        if not member(pv, extend(W, image_span)):
            work["merged_rejects"] += 1
            return True
        reducer = pivots(W)
        need = project(pv, reducer)
        for b in image:
            work["image_probes"] += 1
            if project(b, reducer) == need:
                return False
        work["image_rejects"] += 1
        return True

    found = []
    rejected_depths = Counter()

    def visit(t, mask, v, L, pv, pl):
        work["prefix_nodes"] += 1
        if t < d:
            if early and pv and reject(t, pv, pl):
                rejected_depths[t] += 1
                work["skipped"] += 1 << (n - t)
                return False
            if t == d - 2:
                work["pass_d_minus_2"] += 1
            tail, ptail = L[1:], pl[1:]
            if visit(t + 1, mask, v, tail, pv, ptail):
                return True
            updated = tuple(a ^ C[t][j] for j, a in enumerate(tail, t + 1))
            if early:
                pv ^= pl[0]
                ptail = tuple(a ^ b for a, b in zip(ptail, projected[t]))
            return visit(t + 1, mask | (1 << t), v ^ L[0], updated, pv, ptail)

        work["blocks"] += 1
        pool = buckets.get(project(v, reduce_cross), ())
        size = 1 << len(S)
        if not pool or (v and not member(v, extend(suffix, L))):
            work["skipped"] += size
            return False
        work["skipped"] += size - len(pool)
        for y, selected, q in pool:
            work["suffix_visits"] += 1
            support = mask | y
            if support.bit_count() >= 2:
                work["checks"] += 1
                if v ^ q ^ parity(L[j - d] for j in selected) == 0:
                    found.append(support)
                    if not full:
                        return True
        return False

    visit(0, 0, 0, (0,) * n, 0, (0,) * d if early else ())
    if full or not found:
        assert work["skipped"] + work["checks"] == (1 << n) - n - 1
    return found, dict(work, rejected_depths=dict(rejected_depths))


def collision(d, k, sat):
    n = d + k
    C = [[0] * n for _ in range(n)]
    pairs = list(combinations(range(d), 2)) + list(combinations(range(d, n), 2))
    for row, (i, j) in enumerate(pairs):
        C[i][j] = C[j][i] = 1 << row
    C[d-2][d-1] = C[d-1][d-2] = C[1][2]
    marker = 1 << len(pairs)
    for i, j in product(range(d), range(d, n)):
        C[i][j] = C[j][i] = marker
    if sat:
        C[0][d] = C[d][0] = marker ^ C[d][d+1]
    return C, len(pairs) + 1


def validate():
    def check(C, m, d):
        eq = rows(C, m)
        truth = [x for x in range(1 << len(C)) if x.bit_count() >= 2 and root(x, eq)]
        for exact in (False, True):
            found, _ = search(C, d, True, full=True, exact_tail=exact)
            assert sorted(found) == truth
        return bool(truth)

    for d, k, sat in product((4, 6), (3, 5), (False, True)):
        C, m = family(d, k, sat)
        assert check(C, m, d) == sat
    for d, k, sat in product((5, 6), (2, 3), (False, True)):
        C, m = collision(d, k, sat)
        assert check(C, m, d) == sat

    rng = Random(20261129)
    sat_count = 0
    for n, r in product(range(6, 10), range(6)):
        d = n // 2
        C = [[0] * n for _ in range(n)]
        for i, j in combinations(range(n), 2):
            limit = 4 if r < 3 and i < d <= j else 1 << n
            C[i][j] = C[j][i] = rng.randrange(1, limit)
        sat_count += check(C, n, d)
    return dict(root_set_checks=80, random_sat=sat_count, random_unsat=24 - sat_count)


def measure():
    results = []
    fixtures = [(family, d, 5) for d in (8, 14, 18)]
    fixtures += [(collision, 5, 3), (collision, 8, 4)]
    for (make, d, k), sat in product(fixtures, (False, True)):
        C, m = make(d, k, sat)
        n = d + k
        eq = rows(C, m)
        raw = b"".join(C[i][j].to_bytes((m + 7) // 8, "little")
                       for i, j in combinations(range(n), 2))
        run = {}
        modes = (True, False) if len(results) % 2 else (False, True)
        for exact in modes:
            start = perf_counter_ns()
            found, work = search(C, d, True, exact_tail=exact)
            ns = perf_counter_ns() - start
            assert bool(found) == sat and all(root(x, eq) for x in found)
            run["exact" if exact else "span"] = dict(roots=found, ns=ns, **work)
        assert run["exact"]["roots"] == run["span"]["roots"]
        assert run["exact"]["suffix_visits"] == run["span"]["suffix_visits"]
        results.append(dict(fixture=make.__name__, d=d, k=k, m=m, sat=sat,
                            sha256=sha256(raw).hexdigest(), **run))
    return results


if __name__ == "__main__":
    print(json.dumps(dict(validation=validate(), cases=measure()), indent=2))
