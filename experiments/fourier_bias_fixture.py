from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

M = 16
atoms = [1, 2, 3, 12, 13, 14]
q = F(1, 3)
p = {x: (1-q)/14 + (q/6 if x in atoms else 0) for x in range(1, 15)}
assert sum(p.values()) == 1
assert all(sum(w for x, w in p.items() if x >> j & 1) == F(1, 2)
           for j in range(4))
assert sum(a ^ b ^ c == 0 for a, b, c in product(atoms, repeat=3)) == 24

hat = [sum(w*(-1)**((h & x).bit_count() % 2) for x, w in p.items())
       for h in range(M)]
beta = max(map(abs, hat[1:]))
assert beta == F(5, 21)

labels = (3, 1, 1, 2, 2)
law = {(0, 0): F(1)}
for mask in labels:
    new = defaultdict(F)
    for (u, v), w in law.items():
        for x, px in p.items():
            new[u ^ (x if mask & 1 else 0),
                v ^ (x if mask & 2 else 0)] += w*px
    law = new

terms = {
    (a, b): prod(hat[(a if l & 1 else 0) ^ (b if l & 2 else 0)]
                 for l in labels)
    for a, b in product(range(M), repeat=2)
}
assert law[0, 0] == sum(terms.values()) / M**2
injective = sum(abs(w) for (a, b), w in terms.items() if a and b and a != b)
assert injective / M**2 <= beta**5
assert law[0, 0] <= beta**5 + F(3, M)
print(beta, F(24, 6**3), law[0, 0])

