from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from operator import xor

def span(vectors):
    space = {0}
    for v in vectors:
        if v not in space:
            space |= {u ^ v for u in space}
    return space

# Four vertices, twins 0 and 1, and three output bits.
columns = range(1, 7)
assert all(sum(v >> j & 1 for v in columns) == 3 for j in range(3))
edges = list(combinations(range(4), 2))
candidates = [s for s in range(16) if s.bit_count() >= 2]
law, root_union, forced = Counter(), set(), set(candidates)
for c, a, b, d in product(columns, repeat=4):
    weights = (c, a, b, a, b, d)
    roots = {s for s in candidates
             if reduce(xor, (w for (i, j), w in zip(edges, weights)
                             if s >> i & s >> j & 1), 0) == 0}
    assert all(s.bit_count() >= 3 for s in roots)
    assert len(roots) == (c == d) + 2 * (a ^ b ^ d == 0)
    law[len(roots)] += 1
    root_union |= roots
    forced &= roots
assert root_union and not forced
assert {j: F(w, 6**4) for j, w in law.items()} == {
    0: F(20, 27), 1: F(4, 27), 2: F(5, 54), 3: F(1, 54)}

deficient = 0
for supports in combinations(candidates, 4):
    types = [sum(((s >> j) & 1) << i for i, s in enumerate(supports))
             for j in range(4)]
    edge_span = span(a & b for a, b in combinations(types, 2))
    if len(edge_span) < 16:
        repeated_span = span(v for v, k in Counter(types).items() if k >= 2)
        assert len(repeated_span) < len(edge_span)
        deficient += 1
assert deficient == 5
print(dict(sorted(law.items())), deficient)

