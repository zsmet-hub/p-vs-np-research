"""Exact checks of the spin-to-product-label embedding. No simulation."""
from collections import Counter
from itertools import combinations
import json


def analyze(n, edges, r, brute=False):
    m = 2*n + r*len(edges)
    fixed = (1 << n)-1
    rows = [(1 << i) | (1 << (n+i)) for i in range(n)]
    for e, (u,v) in enumerate(edges):
        start = 2*n + e*r
        rows.append((1 << u) | (1 << v) | (1 << start))
        rows.extend((1 << (start+j-1)) | (1 << (start+j)) for j in range(1,r))
    assert all(row.bit_count() <= 3 for row in rows)
    rhs = fixed

    def syndrome(z):
        return sum(((row & z).bit_count() % 2) << i for i,row in enumerate(rows))

    def cut(s):
        return sum(((s >> u) ^ (s >> v)) & 1 for u,v in edges)

    def labels(s):
        return s | ((s ^ fixed) << n) | sum(
            (((1 << r)-1) << (2*n+r*i))
            for i, (u,v) in enumerate(edges) if ((s >> u) ^ (s >> v)) & 1)

    degrees = [sum(v in e for e in edges) for v in range(n)]
    cap = 2 + r*max(degrees)
    by_magnetization = Counter()
    all_labels = []
    for s in range(1 << n):
        z = labels(s)
        all_labels.append(z)
        assert syndrome(z) == rhs
        assert z.bit_count() == n + r*cut(s)
        assert cut(s) == cut(s ^ fixed)
        by_magnetization[s.bit_count()] += 3**(m-z.bit_count())
        for j in range(n):
            assert (z ^ labels(s ^ (1 << j))).bit_count() == 2 + r*degrees[j]
    assert len(set(all_labels)) == 1 << n
    if brute:
        assert {x for x in range(1 << m) if syndrome(x)==rhs} == set(all_labels)
    for (s,z),(t,w) in combinations(enumerate(all_labels),2):
        if (z ^ w).bit_count() <= cap:
            assert 2*(s ^ t).bit_count() <= cap
    assert [by_magnetization[i] for i in range(n+1)] == [
        by_magnetization[n-i] for i in range(n+1)]
    return dict(n=n, edges=len(edges), copies=r, labels=m, cap=cap,
                spin_assignments=1<<n, label_assignments_bruted=(1<<m if brute else 0),
                histogram=dict(sorted(by_magnetization.items())))


if __name__ == "__main__":
    edges_cube = [(v, v ^ (1 << i)) for v in range(8) for i in range(3)
                  if v < (v ^ (1 << i))]
    controls = [analyze(3, [(0,1),(1,2),(0,2)], 1,True),
                analyze(4, [(0,1),(1,2),(2,3),(0,3)], 2,True),
                analyze(8, edges_cube, 4)]
    print(json.dumps(controls,indent=2))
