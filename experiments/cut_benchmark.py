"""Fixed-width cut sweep. Place beside compact_order_benchmark.py."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from time import perf_counter_ns

from compact_order_benchmark import add, family, parity, root, rows, solve

CUTS = {
    "original": (),
    "gate": ((0, 3),),
    "y0": ((2, 0),),
    "y1": ((2, 1),),
    "gate-y0": ((0, 0),),
    "gate-y1": ((0, 1),),
    "both-y": ((2, 0), (3, 1)),
    "gate-both-y": ((0, 0), (2, 1)),
}


def relabel(C, d, swaps):
    prefix = set(range(d))
    for i, j in swaps:
        prefix.remove(i)
        prefix.add(d + j)
    order = sorted(prefix) + sorted(set(range(len(C))) - prefix)
    return [[C[i][j] for j in order] for i in order], order


def restore(mask, order):
    return sum(1 << j for i, j in enumerate(order) if mask >> i & 1)


def span(vectors):
    basis = {}
    for v in vectors:
        add(basis, v)
    return basis


def quotient_profile(C, d):
    P, S = range(d), range(d, len(C))
    basis = span(C[i][j] for i, j in product(P, S))
    pivots = sorted(basis.items(), reverse=True)

    def project(v):
        for bit, row in pivots:
            if v & bit:
                v ^= row
        return v

    def histogram(side):
        projected = {(i, j): project(C[i][j]) for i, j in combinations(side, 2)}
        counts = Counter()

        def visit(start, selected, v):
            counts[v] += 1
            for j in range(start, side.stop):
                delta = parity(projected[i, j] for i in selected)
                visit(j + 1, selected + (j,), v ^ delta)

        visit(side.start, (), 0)
        return counts, len(span(projected.values()))

    prefixes, pr = histogram(P)
    buckets, sr = histogram(S)
    absent = sum(count for key, count in prefixes.items() if key not in buckets)
    sizes = list(buckets.values())
    assert sum(sizes) == 1 << len(S) and sum(prefixes.values()) == 1 << d
    return dict(cross_rank=len(basis), prefix_rank=pr, suffix_rank=sr,
                keys=len(buckets), zero_bucket=buckets[0], largest=max(sizes),
                occupancy=dict(sorted(Counter(sizes).items())),
                collision_pairs=sum(s * (s - 1) // 2 for s in sizes),
                rejectable_prefixes=absent, prefix_keys=len(prefixes),
                pooled_candidates=sum(count * buckets[key] for key, count in prefixes.items()))


def check(C, m, d, swaps):
    eq = rows(C, m)
    truth = {x for x in range(1 << len(C)) if x.bit_count() >= 2 and root(x, eq)}
    moved, order = relabel(C, d, swaps)
    for indexed in (False, True):
        found, _ = solve(moved, range(d), indexed, full=True)
        assert sorted(restore(x, order) for x in found) == sorted(truth)
    return bool(truth)


def validate():
    checks = 0
    for d, sat in product((4, 6), (False, True)):
        C, m = family(d, 5, sat)
        for swaps in CUTS.values():
            assert check(C, m, d, swaps) == sat
            checks += 2

    controls = {}
    for name, pp, ss, expected in (
        ("vacuous", 1, 1, (1, 4, 0)),
        ("single_bucket_rejects", 2, 1, (1, 4, 1)),
        ("no_rejection_filters", 1, 2, (2, 3, 0)),
    ):
        C = [[int(i != j) for j in range(4)] for i in range(4)]
        C[0][1] = C[1][0] = pp
        C[2][3] = C[3][2] = ss
        control_sat = check(C, 2, 2, ())
        p = quotient_profile(C, 2)
        assert (p["keys"], p["zero_bucket"], p["rejectable_prefixes"]) == expected
        controls[name] = dict(profile=p, sat=control_sat)
        checks += 2
    return dict(full_root_set_checks=checks, controls=controls)


def measure():
    records = []
    for d, k, sat in product((9, 13, 15), (4, 6), (False, True)):
        C, m = family(d, k, sat)
        n = len(C)
        eq = rows(C, m)
        raw = b"".join(C[i][j].to_bytes((m + 7) // 8, "little")
                       for i, j in combinations(range(n), 2))
        for name, swaps in CUTS.items():
            moved, order = relabel(C, d, swaps)
            profile = quotient_profile(moved, d)
            methods = ("quotient", "span") if len(records) % 2 else ("span", "quotient")
            runs = {}
            for method in methods:
                start = perf_counter_ns()
                found, work = solve(moved, range(d), method == "quotient")
                ns = perf_counter_ns() - start
                assert bool(found) == sat
                witnesses = [restore(x, order) for x in found]
                assert all(x.bit_count() >= 3 and root(x, eq) for x in witnesses)
                if not sat:
                    assert work["prefix_nodes"] == (1 << (d + 1)) - 1
                    assert work["checks"] + work["skipped"] == (1 << n) - n - 1
                    if method == "quotient":
                        assert work.get("quotient_rejects", 0) == profile["rejectable_prefixes"]
                runs[method] = dict(roots=witnesses, ns=ns, **work)
            assert runs["span"]["roots"] == runs["quotient"]["roots"]
            assert runs["span"]["prefix_nodes"] == runs["quotient"]["prefix_nodes"]
            records.append(dict(d=d, k=k, m=m, sat=sat, cut=name, order=order,
                                sha256=sha256(raw).hexdigest(), profile=profile, **runs))
    return records


if __name__ == "__main__":
    print(json.dumps(dict(validation=validate(), cases=measure()), indent=2))
