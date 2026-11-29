"""Regress dependent pivots, then check every cut against brute force."""
from itertools import combinations
from random import Random
from affine_fiber_cut import count_cut, holds

rows = [{4, 2}, {2, 1}]
assert count_cut(rows, 3, 0)[0] == 2
rng = Random(137543)
cuts = 0
for n in range(1, 9):
    monomials = [0, *(1 << i for i in range(n)),
                  *((1 << i) | (1 << j) for i,j in combinations(range(n),2))]
    for _ in range(24):
        rows = [{a for a in monomials if rng.randrange(4) == 0}
                for j in range(rng.randrange(6))]
        expected = sum(holds(rows, x) for x in range(1 << n))
        for cut in range(n+1):
            assert count_cut(rows, n, cut)[0] == expected
            cuts += 1
print(f"One dependent-pivot regression and {cuts} brute-force cut comparisons")
