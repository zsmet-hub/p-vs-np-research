from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from operator import xor

a, ones = 1, 7
spokes = ((6, 6, 1, 1), (6, 1, 6, 1))

def shifts(S):
    x, y = [reduce(xor, (v for i, v in enumerate(row) if S >> i & 1), 0)
            for row in spokes]
    return (0, x, y, x ^ y ^ a)

hist = Counter(tuple(sorted(Counter(shifts(S)).values())) for S in range(16))
assert hist == {(1, 3): 4, (1, 1, 2): 12}

# Direct evaluation with each exterior column fixed to 2.
edges = [(i, j, a if j < 2 else spokes[i][j-2] if i < 2 else 2)
         for i, j in combinations(range(6), 2)]
for S in range(16):
    k = S.bit_count()
    q = 2 * ((k*(k-1)//2) % 2)
    for T in range(4):
        X = (S << 2) | T
        value = reduce(xor, (v for i, j, v in edges if X >> i & X >> j & 1), 0)
        assert value == q ^ shifts(S)[T]
assert shifts(15) == (0, 0, 0, a)

# Random screened exterior columns on the full exterior clique.
mass = Counter({0: 1})
for _ in range(6):
    mass = Counter({y: sum(mass[y ^ v] for v in range(1, ones))
                    for y in range(8)})
assert sum(mass.values()) == 6**6
assert F(mass[0], 6**6) == F(61, 486)   # Three roots
assert F(mass[a], 6**6) == F(91, 729)   # One root
print(dict(hist), F(mass[0], 6**6), F(mass[a], 6**6))
