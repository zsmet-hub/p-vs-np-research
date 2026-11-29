"""Exact root counts from a row-space certificate and frontier syndromes."""
from collections import Counter
from itertools import combinations, product
import json
from random import Random
from time import perf_counter_ns

from compact_order_benchmark import parity
from early_prefix_benchmark import extend, member
from guard_order_benchmark import truth_table
from lookahead_barrier import family, permits


def bits(v):
    while v:
        low = v & -v
        yield low.bit_length() - 1
        v ^= low


def row_masks(C, m, pairs):
    result = [0] * m
    for p, (i, j) in enumerate(pairs):
        for r in bits(C[i][j]):
            result[r] |= 1 << p
    return result


def columns(n, pairs, masks):
    C = [[0] * n for _ in range(n)]
    for r, row in enumerate(masks):
        for p in bits(row):
            i, j = pairs[p]
            C[i][j] |= 1 << r
            C[j][i] = C[i][j]
    return C


def count(C, m, a, width, cap, certificate=None):
    n = len(C)
    pairs = tuple(combinations(range(n), 2))
    original = row_masks(C, m, pairs)
    base = extend({}, original)
    masks = original if certificate is None else certificate
    if certificate is not None:
        if len(extend({}, masks)) != len(base) or len(extend(base, masks)) != len(base):
            raise ValueError("row space mismatch")

    head, terminal = [0] * a, 0
    for r, row in enumerate(masks):
        edges = [pairs[p] for p in bits(row)]
        anchors = {j for i, j in edges if j < a}
        if not anchors:
            terminal |= 1 << r
            continue
        if len(anchors) != 1:
            raise ValueError("row has incompatible data heads")
        j, = anchors
        if any(i < a <= k and i != j for i, k in edges):
            raise ValueError("row has incompatible data heads")
        head[j] |= 1 << r

    allowed = {pair for p, pair in enumerate(pairs)
               if pair[0] >= a and not member(1 << p, base)}

    def clique(S):
        return all(pair in allowed for pair in combinations(S, 2))

    Y = range(a, n)
    if any(clique(S) for S in combinations(Y, width + 1)):
        raise ValueError("selector clique exceeds width")

    D = columns(n, pairs, masks)
    future = [parity(D[i][j] for j in range(i + 1, a)) for i in range(a)]
    work = Counter()
    total = 0
    for size in range(width + 1):
        for S in combinations(Y, size):
            if not clique(S):
                continue
            work["selectors"] += 1
            constant = parity(D[i][j] for i, j in combinations(S, 2))
            linear = [parity(D[i][y] for y in S) for i in range(a)]
            advance = [f ^ (v & terminal) for f, v in zip(future, linear)]
            live = terminal | sum(head)
            states = {0: 1}
            for j in range(a):
                live ^= head[j]
                rank = len(extend({}, (v & live for v in advance[:j + 1])))
                if rank > cap:
                    raise ValueError("frontier rank exceeds cap")
                work["rank"] = max(work["rank"], rank)
                work["states"] += len(states)
                work["peak"] = max(work["peak"], len(states))
                nxt = Counter()
                for state, multiplicity in states.items():
                    tail = state & live
                    if not constant & head[j]:
                        nxt[tail] += multiplicity
                    if not (constant ^ state ^ linear[j]) & head[j]:
                        nxt[tail ^ advance[j]] += multiplicity
                states = nxt
            work["peak"] = max(work["peak"], len(states))
            total += states.get(constant & terminal, 0)
    return dict(roots=total, extra=total - n - 1, **work)


def encode(n, equations):
    pairs = tuple(combinations(range(n), 2))
    index = {pair: 1 << i for i, pair in enumerate(pairs)}
    return pairs, [parity(index[e] for e in row) for row in equations]


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def validate():
    checks = 0
    for a, r, sat in product((2, 4, 6), (1, 2), (False, True)):
        C, _, m = family(a, r, sat)
        result = count(C, m, a, 2 if sat else 1, 2)
        assert result["extra"] == len(truth_table(C)) == (fib(a + 1) if sat else 0)
        checks += 1

    rng = Random(611029)
    random_sat = 0
    for a, _ in product((3, 5, 7), range(8)):
        n = a + 3
        Y = range(a, n)
        eq = [[(a, a + 2)], list(combinations(Y, 2)), list(product(range(a), Y))]
        for j in range(1, a):
            for start, step in ((0, 1), (1, 2)):
                data = [(i, j) for i in range(start, j, step)]
                if data:
                    cross = [(j, y) for y in Y if rng.getrandbits(1)]
                    constant = [(a, a + 1)] if rng.getrandbits(1) else []
                    eq.append(data + cross + constant)
        pairs, cert = encode(n, eq)
        scrambled = cert.copy()
        for _ in range(3 * len(cert)):
            p, q = rng.sample(range(len(cert)), 2)
            scrambled[p] ^= scrambled[q]
        rng.shuffle(scrambled)
        C = columns(n, pairs, scrambled)
        result = count(C, len(cert), a, 2, 2, cert)
        assert result["extra"] == len(truth_table(C))
        random_sat += bool(result["extra"])
        checks += 1

    eq = [[(0, 1)], [(1, 2), (3, 4)], [(0, 2)], list(product(range(3), (3, 4)))]
    pairs, cert = encode(5, eq)
    C = columns(5, pairs, cert)
    roots = truth_table(C)
    assert roots == [30] and count(C, 4, 3, 2, 2)["extra"] == 1
    assert permits(C, (0, 3, 4), (1, 2), ()) and not any(x & 25 == 25 for x in roots)

    pairs, cert = encode(4, [[(0, 1)], [(0, 2), (2, 3)], [(1, 2)],
                             [(0, 3), (1, 3), (2, 3)]])
    C = columns(4, pairs, cert)
    roots = truth_table(C)
    continuations = [sum((8 | p | tail) in roots for tail in (0, 4)) for p in (1, 2)]
    assert roots == [13] and continuations == [1, 0]
    assert count(C, 4, 3, 1, 2)["extra"] == 1
    try:
        count(C, 4, 3, 1, 1)
    except ValueError as e:
        assert str(e) == "frontier rank exceeds cap"
    else:
        raise AssertionError("false one-bit certificate accepted")
    return dict(tiny_counts=checks + 2, scrambled_sat=random_sat,
                span_gap_roots=[30], parity_gap_roots=roots, continuations=continuations)


def measure():
    output = []
    for a, sat in product((16, 64, 192, 512), (False, True)):
        C, _, m = family(a, 2, sat)
        start = perf_counter_ns()
        result = count(C, m, a, 2 if sat else 1, 2)
        ns = perf_counter_ns() - start
        assert result["extra"] == (fib(a + 1) if sat else 0)
        output.append(dict(a=a, n=len(C), m=m, sat=sat, ns=ns, **result))
    return output


if __name__ == "__main__":
    print(json.dumps(dict(validation=validate(), cases=measure()), indent=2))

