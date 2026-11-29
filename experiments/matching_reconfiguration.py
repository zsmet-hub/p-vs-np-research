"""Finite controls for local moves on A(x_i y_i)=b; stdlib only."""
from itertools import combinations, product
import json


def span(words):
    out = {0}
    for word in words:
        out |= {value ^ word for value in out}
    return out


def label(raw, m):
    return sum((((raw >> (2*i)) & 3) == 3) << i for i in range(m))


def syndrome(rows, x):
    return sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))


def brute_components(vertices, k):
    unseen = set(vertices)
    out = set()
    while unseen:
        root = unseen.pop()
        stack = [root]
        component = {root}
        while stack:
            u = stack.pop()
            neighbors = {v for v in unseen if (u ^ v).bit_count() <= k}
            unseen -= neighbors
            stack.extend(neighbors)
            component |= neighbors
        out.add(frozenset(component))
    return out


def verify_raw():
    checks = 0
    for m in range(1, 4):
        for rows in product(range(1 << m), repeat=2):
            for b in range(4):
                feasible = {x: label(x, m) for x in range(1 << (2*m))
                            if syndrome(rows, label(x, m)) == b}
                for k in range(1, 2*m+1):
                    w = span(y for y in range(1 << m)
                             if y.bit_count() <= k and syndrome(rows, y) == 0)
                    expected = {frozenset(v for v, y in feasible.items() if (x ^ y) in w)
                                for x in set(feasible.values())}
                    assert expected == brute_components(feasible, k), (rows, b, k)
                    checks += 1
    return checks


def verify_decoding():
    checks = 0
    for m in range(1, 4):
        short = range(1 << m)
        spaces = {frozenset(span(g)) for g in product(short, repeat=m)}
        for c in spaces:
            for v in short:
                marker = (((1 << m) - 1) << m) | v
                lifted = c | {marker ^ x for x in c}
                for t in range(m+1):
                    w = span(x for x in lifted if x.bit_count() <= m+t)
                    near = any((x ^ v).bit_count() <= t for x in c)
                    assert (marker in w) == (w == lifted) == near
                    checks += 1
    return checks


def is_simple_cycle(edges):
    if not edges:
        return False
    degree = {}
    for u, v in edges:
        degree[u] = degree.get(u, 0) + 1
        degree[v] = degree.get(v, 0) + 1
    if set(degree.values()) != {2}:
        return False
    seen = {edges[0][0]}
    for _ in degree:
        for u, v in edges:
            if u in seen or v in seen:
                seen.update((u, v))
    return len(seen) == len(degree)


def verify_graphic():
    graphs = checks = 0
    for n in range(1, 6):
        all_edges = list(combinations(range(n), 2))
        for g in range(1 << len(all_edges)):
            edges = [e for j,e in enumerate(all_edges) if (g >> j) & 1]
            m = len(edges)
            rows = tuple(sum(1 << j for j,e in enumerate(edges) if i in e) for i in range(n))
            code = [x for x in range(1 << m) if syndrome(rows, x) == 0]
            simple = [x for x in code if is_simple_cycle([e for j,e in enumerate(edges) if (x >> j) & 1])]
            for k in range(m+1):
                assert span(x for x in code if x.bit_count() <= k) == span(
                    x for x in simple if x.bit_count() <= k)
                checks += 1
            graphs += 1
    return graphs, checks


if __name__ == "__main__":
    graphs, thresholds = verify_graphic()
    print(json.dumps({"raw_component_cases": verify_raw(),
                      "decoding_cases": verify_decoding(),
                      "labeled_simple_graphs": graphs,
                      "graphic_threshold_cases": thresholds}, indent=2))
