"""End-to-end codec checks, algebraic negative controls, and measured sizes."""
from argparse import ArgumentParser
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
from time import perf_counter

from compact_receipt import (CountPlan, BitsOut, comb_tree, decode_and_verify,
                             encode, leaf_count, size_bound)
from sorted_count_check import verify_tables


def brute(n, rows, rhs, clauses):
    return sum(all(sum(a * b for a, b in zip(x, row)) % 2 == charge
                   for row, charge in zip(rows, rhs))
               and all(any(x[i] == sign for i, sign in c) for c in clauses)
               for x in product((0, 1), repeat=n))


def check(n, rows, rhs, clauses, tree, expected, mutate=False):
    plan = CountPlan(n, rows, rhs, clauses, tree)
    tables = plan.receipt()
    payload, bits = encode(n, rows, rhs, clauses, tree, tables, expected)
    assert bits == size_bound(n, clauses, plan, tables)
    assert len(payload) == (bits + 7)//8
    assert decode_and_verify(n, rows, rhs, clauses, payload) == (True, expected)
    rejected = 0
    if mutate:
        # Every one-bit change must be rejected or verify the SAME true count.
        for i in range(len(payload) * 8):
            bad = bytearray(payload)
            bad[i//8] ^= 1 << (7-i%8)
            ok, count = decode_and_verify(n, rows, rhs, clauses, bytes(bad))
            assert not ok or count == expected
            rejected += not ok
        for end in range(len(payload)):
            assert decode_and_verify(n, rows, rhs, clauses, payload[:end]) == (False, None)
            rejected += 1
        assert decode_and_verify(n, rows, rhs, clauses, payload + b"\0") == (False, None)
        rejected += 1
    return dict(n=n, nodes=len(plan.rules) if not plan.trivial else 0,
                width=max((d for d, _, _ in plan.rules), default=0)
                      if not plan.trivial else 0,
                table_rows=sum(map(len, tables)), bits=bits, bytes=len(payload),
                count=expected, rejected_mutations=rejected), payload


def fib(index):
    a, b = 0, 1
    for _ in range(index):
        a, b = b, a + b
    return a


def main(fixtures_out=None):
    start = perf_counter()
    stats = dict(exhaustive_formulas=0, rejected_mutations=0)
    # Every 0/1/2-variable formula with 0/1 XOR rows, and up to 2 clauses
    # drawn from empty, unit, binary and tautological/duplicate literal clauses.
    for n in range(3):
        literals = [(i, s) for i in range(n) for s in (0, 1)]
        inventory = [[]] + [[lit] for lit in literals]
        inventory += [[a, b] for a in literals for b in literals]
        xor_inputs = [([], 0)] + [([r], b) for r in range(2**n) for b in (0, 1)]
        for m in range(3):
            for clauses in product(inventory, repeat=m):
                for rows, rhs in xor_inputs:
                    want = brute(n, [tuple((r//2**i)%2 for i in range(n)) for r in rows],
                                 [(rhs//2**j)%2 for j in range(len(rows))], clauses)
                    tree = comb_tree(leaf_count(n, clauses))
                    # Deterministic mutation sampling; every formula is checked.
                    mutate = stats["exhaustive_formulas"] % 113 == 0
                    result, _ = check(n, rows, rhs, clauses, tree, want, mutate)
                    stats["exhaustive_formulas"] += 1
                    stats["rejected_mutations"] += result["rejected_mutations"]
    # Mixed XOR/CNF alias-path family. Rank t; leaf width <=2, serial cuts <=1.
    family = []
    for t in (2, 4, 8, 16, 32, 64):
        n = 2*t
        rows = [2**i + 2**(t+i) for i in range(t)]
        clauses = [[(i, 1), (t+i+1, 1)] for i in range(t-1)]
        ids = [t] + list(range(t-1)) + [t-1]
        tree = [ids[0]]
        for i in ids[1:]:
            tree.extend((i, None))
        result, payload = check(n, rows, 0, clauses, tree, fib(t+2), mutate=t<=8)
        assert result["width"] <= 2
        family.append(result)
        if t == 8 and fixtures_out is not None:
            fixtures_out.mkdir(parents=True, exist_ok=True)
            fixtures_out.joinpath("alias_path_8.receipt").write_bytes(payload)
            fixtures_out.joinpath("alias_path_8.formula.json").write_text(
                json.dumps(dict(n=n, rows=rows, rhs=0, clauses=clauses,
                                expected=fib(t+2)), indent=2) + "\n")
    # Negative control: wide identical clauses require exponentially many rows
    # in THIS explicit table model, despite a trivial scalar counting formula.
    wide = []
    for k in range(1, 11):
        c = [(i, 1) for i in range(k)]
        result, _ = check(k, [], 0, [c, c], [0, 1, None], 2**k-1)
        assert result["table_rows"] == 2*(2**k-1)+1
        assert result["bits"] == 2*(k+1)*2**k + 2*k + 9
        wide.append(result)
    # Compatibility is essential: multiplying child totals certifies a false 1.
    p = CountPlan(1, [], 0, [[(0, 1)], [(0, 0)]], [0, 1, None])
    exact = p.receipt()
    assert exact == [[(1, 1)], [(0, 1)], []]
    forged = deepcopy(exact)
    forged[-1] = [(0, 1)]
    assert not p.verify_count(forged, 1)
    assert not verify_tables(p, forged, 1)
    # Exact boundary labels, inventory and positive integer types all matter.
    for forged in ([[ (0, 1)], [(0, 1)], []],
                   [[(1, 1), (1, 1)], [(0, 1)], []],
                   [[(1, True)], [(0, 1)], []],
                   [[(1, 0)], [(0, 1)], []],
                   [[(1, -1)], [(0, 1)], []],
                   [[(1, 2)], [(0, 1)], []]):
        assert not verify_tables(p, forged, 0)
    # Saturating 2**128 row-count field in a short receipt must fail before a
    # row-allocation loop. Parent and leaves have d=128, but payload has no rows.
    k = 128
    c = [(i, 1) for i in range(k)]
    bad = BitsOut()
    bad.put(1, 1)
    bad.put(0, k+1)
    for tag, idx in ((1, 0), (1, 1), (0, None)):
        bad.put(tag, 1)
        if idx is not None:
            bad.put(idx, 1)
    bad.put(2**k, k+1)
    short_start = perf_counter()
    assert decode_and_verify(k, [], 0, [c, c], bad.finish()) == (False, None)
    short_elapsed = perf_counter() - short_start
    stats.update(alias_path_family=family, exponential_table_control=wide,
                 incompatible_product_forgery_rejected=True,
                 targeted_table_forgery_controls=7,
                 width_128_short_forgery_bytes=len(bad.finish()),
                 width_128_short_forgery_seconds=round(short_elapsed, 6),
                 elapsed_seconds=round(perf_counter()-start, 6))
    print(json.dumps(stats, indent=2, sort_keys=True))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures-out", type=Path, help="Optional directory for generated examples")
    main(parser.parse_args().fixtures_out)
