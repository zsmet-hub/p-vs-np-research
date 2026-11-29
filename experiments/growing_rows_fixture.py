from fractions import Fraction as F
from itertools import combinations, product
from math import prod

k, n, r = 7, 10, 4
rows = []
for i in range(1, k, 2):
    children = (range(i), [i], [i+1])
    rows.append({(1 << u) | (1 << v)
                 for a, b in combinations(children, 2) for u in a for v in b})
pivots = {min(row) for row in rows}
rows += [{e} for e in sorted(set.union(*rows) - pivots)[:r-len(rows)]]
span = {frozenset()}
for row in rows:
    span |= {value ^ row for value in span}
assert len(span) == 1 << r

zeros = {s for s in range(1 << n)
         if all(sum(s & e == e for e in row) % 2 == 0 for row in rows)}
assert zeros == {s for s in range(1 << n)
                 if (s & ((1 << k)-1)).bit_count() <= 1}
assert len(zeros) == 64
assert sum(s.bit_count() >= 3 for s in zeros) == 29
assert sum(1 << j for j in range(k, n)) in zeros

p, m0 = F(1, 5), 3
z, x = (1-p)**m0, (p/(1-p))**2
formulas = [
    z**3*((1+3*x)**m0-3*(1+x)**m0+2)/(1-z)**3,
    0,
    z**3*((1+3*x)**m0-(1+x)**m0)/(1-z),
    z**3*(1+3*x)**m0,
]
for labels, expected in zip(((0,0,0), (0,0,1), (0,1,1), (1,2,3)), formulas):
    mass = root = 0
    for cols in product(range(1 << m0), repeat=3):
        if any(not (q or v) for q, v in zip(labels, cols)):
            continue
        weight = prod(4**(m0-v.bit_count()) for v in cols)
        mass += weight
        if labels[0]^labels[1]^labels[2] == 0 and cols[0]^cols[1]^cols[2] == 0:
            root += weight
    assert F(root, mass) == expected
    print(labels, expected)
