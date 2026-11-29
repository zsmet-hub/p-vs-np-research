"""Exact squarefree counts for a supplied partition and fixed order.

Rows are nonnegative integer masks in lexicographic pair coordinates.
As a CLI, read one JSON object of solve keyword arguments from stdin.
"""
from collections import Counter
from functools import reduce
from itertools import combinations
import json
from operator import xor
import sys
from time import perf_counter_ns


class OutsideClass(ValueError):
    pass


class CapExceeded(ValueError):
    def __init__(self, kind, cap, required, support, cut=None):
        self.details = dict(kind=kind, cap=cap, required_at_least=required,
                            support=support, cut=cut)
        if kind == "rank":
            text = f"frontier rank {required} exceeds cap {cap} at cut {cut}, support {support}"
        else:
            text = f"selector clique exceeds cap {cap}, witness {support}"
        super().__init__(text)


def parity(values):
    return reduce(xor, values, 0)


def bits(v):
    while v:
        low = v & -v
        yield low.bit_length() - 1
        v ^= low


def columns(n, pairs, rows):
    D = [[0] * n for _ in range(n)]
    for r, row in enumerate(rows):
        for p in bits(row):
            i, j = pairs[p]
            D[i][j] |= 1 << r
            D[j][i] = D[i][j]
    return D


def add(B, v):
    while v:
        p = v.bit_length() - 1
        if p not in B:
            B[p] = v
            return True
        v ^= B[p]
    return False


def basis(rows):
    B = {}
    for r in rows:
        add(B, r)
    return list(B.values())


def kernel(rows, f, target=()):
    B = {v.bit_length() - 1: (v, 0) for v in basis(target)}
    result = []
    for r in rows:
        v = f(r)
        while v:
            p = v.bit_length() - 1
            if p not in B:
                B[p] = v, r
                break
            w, s = B[p]
            v, r = v ^ w, r ^ s
        else:
            if r:
                result.append(r)
    return result


class Layout:
    def __init__(self, n, a):
        self.n, self.a = n, a
        self.pairs = tuple(combinations(range(n), 2))
        self.bit = {e: 1 << p for p, e in enumerate(self.pairs)}
        self.limit = 1 << len(self.pairs)
        self.data = [0] * a
        self.cross = [0] * a
        self.selector = 0
        for (i, j), bit in self.bit.items():
            if j < a:
                self.data[j] |= bit
            elif i < a:
                self.cross[i] |= bit
            else:
                self.selector |= bit

    def edges(self, r):
        if not isinstance(r, int) or not 0 <= r < self.limit:
            raise ValueError("invalid row coordinates")
        return [self.pairs[p] for p in bits(r)]

    def tag(self, r):
        edges = self.edges(r)
        heads = {j for i, j in edges if j < self.a}
        if not heads:
            return -1
        if len(heads) == 1:
            j, = heads
            if not r & ~(self.data[j] | self.cross[j] | self.selector):
                return j
        raise ValueError("illegal head row")

    def cross_value(self, r, S):
        v = 0
        for i, j in self.edges(r):
            if i < self.a and j in S:
                v ^= 1 << i
        return v

    def head_value(self, r, t):
        return sum(1 << i for i, j in self.edges(r) if i < t <= j < self.a)

class Certificate:
    def __init__(self, L, rows):
        self.L = L
        self.W = basis(rows)
        self.frontiers = None
        self.T = kernel(self.W, lambda r: r & sum(L.data))
        self.H, self.U, self.absorbed = [], [], []
        absorbable = {}
        for j, q in enumerate(L.data):
            mask = q | L.cross[j] | L.selector
            intersection = kernel(self.W, lambda r: r & ~mask)
            pivots = {}
            lifts = [h for h in intersection if add(pivots, h & q)]
            self.H += lifts
            if lifts:
                local = kernel(intersection, lambda r: r & q)
                for u in local:
                    if add(absorbable, u):
                        self.U.append(u)
                        self.absorbed.append(lifts[0] ^ u)
        if len(self.T) + len(self.H) != len(self.W):
            raise OutsideClass("legal intersections do not span W")

    def check(self, rows):
        for r in rows:
            self.L.tag(r)
        if len(basis(rows)) != len(self.W) or len(basis(self.W + rows)) != len(self.W):
            raise ValueError("row span mismatch")

    def head_space(self, t):
        return basis(self.L.head_value(h, t) for h in self.H)

    def minimum(self, S):
        B = {}
        for u in self.U:
            add(B, u)
        if self.frontiers is None:
            self.frontiers = [self.head_space(t) for t in range(self.L.a + 1)]
        cross = {r: self.L.cross_value(r, S) for r in self.T}
        section = []
        for t in reversed(range(self.L.a + 1)):
            mask = (1 << t) - 1
            eligible = kernel(self.T, lambda r: cross[r] & mask, self.frontiers[t])
            section.extend(r for r in eligible if add(B, r))
        rows = self.H + self.absorbed + section
        self.check(rows)
        return rows, section


def relabel(n, rows, order):
    pairs = tuple(combinations(range(n), 2))
    index = {pair: p for p, pair in enumerate(pairs)}
    new_bits = [0] * len(pairs)
    for p, (i, j) in enumerate(pairs):
        old = tuple(sorted((order[i], order[j])))
        new_bits[index[old]] = 1 << p
    return [sum(new_bits[p] for p in bits(row)) for row in rows]


def supports(model, width, order):
    L = model.L
    pivots = {r.bit_length() - 1: r for r in model.W}
    allowed = {e for e in combinations(range(L.a, L.n), 2)
               if add(pivots.copy(), L.bit[e])}

    def clique(S):
        return all(e in allowed for e in combinations(S, 2))

    Y = range(L.a, L.n)
    for S in combinations(Y, width + 1):
        if clique(S):
            raise CapExceeded("clique", width, width + 1, tuple(sorted(order[y] for y in S)))
    for size in range(min(width, len(Y)) + 1):
        yield from (S for S in combinations(Y, size) if clique(S))


def prepare(L, rows):
    heads = [0] * L.a
    terminal = 0
    for r, row in enumerate(rows):
        head = L.tag(row)
        if head < 0:
            terminal |= 1 << r
        else:
            heads[head] |= 1 << r
    D = columns(L.n, L.pairs, rows)
    future = [parity(D[i][j] for j in range(i + 1, L.a)) for i in range(L.a)]
    return heads, terminal, D, future


def count_fixed(table, S, labels, cap):
    heads, terminal, D, future = table
    constant = parity(D[i][j] for i, j in combinations(S, 2))
    linear = [parity(D[i][y] for y in S) for i in range(len(heads))]
    advance = [f ^ (l & terminal) for f, l in zip(future, linear)]
    live = terminal | sum(heads)
    masks, ranks = [], [0]
    for j, head in enumerate(heads):
        live ^= head
        masks.append(live)
        rank = len(basis(v & live for v in advance[:j + 1]))
        if rank > cap:
            raise CapExceeded("rank", cap, rank, labels, j + 1)
        ranks.append(rank)

    states = {0: 1}
    processed, peak = 0, 1
    for j, (head, live) in enumerate(zip(heads, masks)):
        processed += len(states)
        nxt = Counter()
        for q, count in states.items():
            tail = q & live
            if not constant & head:
                nxt[tail] += count
            if not (constant ^ q ^ linear[j]) & head:
                nxt[tail ^ advance[j]] += count
        states = nxt
        peak = max(peak, len(states))
    return dict(support=labels, roots=states.get(constant & terminal, 0),
                profile=ranks, rank=max(ranks), states=processed, peak=peak)


def solve(n, data, selectors, rows, width, cap, mode="optimized", *, timings=None):
    if type(n) is not int or n < 0:
        raise ValueError("invalid variable count")
    data, selectors = tuple(data), tuple(selectors)
    order = data + selectors
    if any(type(x) is not int for x in order) or sorted(order) != list(range(n)):
        raise ValueError("invalid partition")
    if any(type(x) is not int or x < 0 for x in (width, cap)):
        raise ValueError("invalid caps")
    if mode not in ("optimized", "normalized"):
        raise ValueError("invalid mode")

    L = Layout(n, len(data))
    rows = list(rows)
    if any(type(row) is not int or not 0 <= row < L.limit for row in rows):
        raise ValueError("invalid row coordinates")
    model = Certificate(L, relabel(n, rows, order))
    choices = list(supports(model, width, order))
    verified = 0
    if mode == "normalized":
        normalized = model.H + model.T
        model.check(normalized)
        table = prepare(L, normalized)
        verified += 1

    records = []
    lift_ns = 0
    for S in choices:
        if mode == "optimized":
            start = perf_counter_ns()
            recovered, _ = model.minimum(S)
            lift_ns += perf_counter_ns() - start
            table = prepare(L, recovered)
            verified += 1
        labels = tuple(sorted(order[y] for y in S))
        records.append(count_fixed(table, S, labels, cap))
    if timings is not None:
        timings["lift_ns"] = lift_ns
    roots = sum(r["roots"] for r in records)
    return dict(mode=mode, roots=roots, extra=roots - n - 1, supports=records,
                verified=verified, rank=max(r["rank"] for r in records),
                states=sum(r["states"] for r in records))


def attempt(*args, **kwargs):
    try:
        return dict(status="counted", **solve(*args, **kwargs))
    except CapExceeded as error:
        return dict(status="cap_exceeded", **error.details)
    except OutsideClass as error:
        return dict(status="outside_class", message=str(error))


if __name__ == "__main__":
    try:
        result = attempt(**json.load(sys.stdin))
    except (TypeError, ValueError) as error:
        result = dict(status="invalid_input", message=str(error))
    print(json.dumps(result))

