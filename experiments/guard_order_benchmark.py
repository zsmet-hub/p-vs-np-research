"""Order and gap checks. Run beside lookahead_barrier.py."""
from collections import Counter
from itertools import combinations, product
import json
from time import perf_counter_ns

from lookahead_barrier import family, permits, subsets, value


def passes(C, fixed, free, suffix, r, work):
    for J in combinations(free, min(r, len(free))):
        work["probes"] += 1
        relaxed = tuple(u for u in free if u not in J)
        if not permits(C, fixed, relaxed, J + suffix):
            return False
    return True


def truth_table(C):
    n = len(C)
    table = [0] * (1 << n)
    for i, j in combinations(range(n), 2):
        table[(1 << i) | (1 << j)] = C[i][j]
    for i in range(n):
        bit = 1 << i
        for mask in range(1 << n):
            if mask & bit:
                table[mask] ^= table[mask ^ bit]
    return [x for x, v in enumerate(table) if x.bit_count() >= 2 and not v]


def gap_rule(fixed, free, r):
    if len(fixed) < 2:
        return True
    gaps = [sum(left < u < right for u in free)
            for left, right in zip(fixed, fixed[1:])]
    return min(gaps) >= r + 1 and gaps[0] + sum(u < fixed[0] for u in free) >= r + 2


def verify_gaps():
    checked = 0
    for a, r in product((4, 6), (1, 2)):
        C, d, _ = family(a, r, False)
        S = tuple(range(d, len(C)))
        for state in product((0, 1, 2), repeat=a):
            fixed = tuple(i for i, v in enumerate(state) if v == 1)
            free = tuple(i for i, v in enumerate(state) if v == 2)
            assert passes(C, fixed, free, S, r, Counter()) == gap_rule(fixed, free, r)
            checked += 1
    return checked


def search(C, order, a, r, sat):
    d = len(order)
    S = tuple(range(d, len(C)))
    work, live, zero_bank = Counter(), Counter(), Counter()
    ascending = tuple(i for i in order if i < a) == tuple(range(a))
    leading = next(t for t, i in enumerate(order) if i >= a)
    roots = []

    def visit(t, fixed):
        work["prefix_nodes"] += 1
        if t == d:
            for picked in subsets(S):
                selected = fixed + picked
                if len(selected) >= 2 and not value(C, selected):
                    roots.append(sum(1 << i for i in selected))
            return
        if not passes(C, fixed, order[t:], S, r, work):
            work["rejected"] += 1
            return
        live[t] += 1
        data = sum(i < a for i in fixed)
        guards = len(fixed) - data
        if guards == 0:
            zero_bank[t] += 1
        if not sat:
            assert guards <= 1
            if ascending and t > leading:
                assert data <= 1
        visit(t + 1, fixed)
        visit(t + 1, fixed + (order[t],))

    visit(0, ())
    if ascending and not sat:
        f, g = 1, 2
        for t in range(leading + 1):
            assert live[t] == f + t // 2
            f, g = g, f + g
    return sorted(roots), dict(work), dict(live), dict(zero_bank)


def trial(a, r, sat, use_oracle):
    C, d, _ = family(a, r, sat)
    data, bank = tuple(range(a)), tuple(range(a, d))
    spaced = tuple(range(r + 1, a, r + 2))
    ell = a // 2
    orders = {
        "data": data + bank,
        "guards": bank + data,
        "split": data[:ell] + bank + data[ell:],
        "spaced": bank + spaced + tuple(i for i in data if i not in spaced),
    }
    truth = truth_table(C) if use_oracle else []
    assert bool(truth) == sat
    records = []
    for name, order in orders.items():
        start = perf_counter_ns()
        roots, work, live, zero_bank = search(C, order, a, r, sat)
        ns = perf_counter_ns() - start
        assert roots == truth
        if not sat and name == "guards":
            b = len(bank)
            assert 1 + a * (a + 1) <= work["prefix_nodes"]
            assert work["prefix_nodes"] <= 1 + b * (b + 1) + (b + 1) * a * (a + 1)
        if not sat and name == "spaced" and len(spaced) < a:
            assert zero_bank[len(bank) + len(spaced)] == 1 << len(spaced)
        records.append(dict(a=a, budget=r, sat=sat, order=name, variables=order,
                            roots=roots, oracle=use_oracle, ns=ns, live=live,
                            zero_bank_live=zero_bank, **work))
    return records


def main():
    gaps = verify_gaps()
    tiny = [row for a, r, sat in product((2, 4, 6), (1, 2), (False, True))
            for row in trial(a, r, sat, True)]
    measured = [row for a, r in product((8, 12, 16), (1, 2))
                for row in trial(a, r, False, False)]
    print(json.dumps(dict(gap_checks=gaps, root_set_checks=len(tiny),
                          tiny=tiny, measured=measured), indent=2))


if __name__ == "__main__":
    main()
