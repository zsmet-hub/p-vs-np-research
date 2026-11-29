from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from operator import xor

def parity(values):
    return reduce(xor, values, 0)

edges = [(1 << i) | (1 << j) for i, j in combinations(range(4), 2)]
triangles = [s for s in range(16) if s.bit_count() == 3]

for star in ((1, 1, 1, 1), (1, 6, 1, 6), (1, 1, 1, 6)):
    total = [0, 0, 0, 0]
    for cols in product(range(1, 7), repeat=6):
        q = {s: parity(v for e, v in zip(edges, cols) if s & e == e)
             for s in range(16) if s.bit_count() >= 2}
        shift = {s: parity(v for i, v in enumerate(star) if s >> i & 1)
                 for s in q}
        pairs = sum(q[s] == shift[s] == 0 for s in q)
        base = sum(shift[s] != 0 and q[s] == 0 for s in q)
        translated = sum(shift[s] != 0 and q[s] == shift[s] for s in q)
        assert 2*pairs + base + translated == sum(
            v == 0 for s in q for v in (q[s], q[s] ^ shift[s]))
        dense = sum(s.bit_count() > 3 and q[s] == 0 for s in q)
        dense += sum(s.bit_count() >= 3 and q[s] == shift[s] for s in q)
        assert dense == 2*pairs + base + translated - sum(
            q[s] == 0 for s in triangles)
        assert parity(q[s] for s in triangles) == 0
        assert not (all(q[s] == 0 for s in triangles[:3])
                    and q[triangles[3]] == shift[triangles[3]])
        for i, v in enumerate((pairs, base, translated, base*translated)):
            total[i] += v
    moments = tuple(F(x, 6**6) for x in total)
    expected = ((0, F(277,486), F(313,486), F(211,729)) if parity(star)
                else (F(61,486), F(4,9), F(14,27), F(14,81)))
    assert moments == expected
    print(star, moments)
