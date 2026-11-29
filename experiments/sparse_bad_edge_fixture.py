from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from operator import xor

def zero_sum(columns, k):
    return sum(not reduce(xor, row, 0) for row in product(columns, repeat=k))

good, star = range(1, 7), (1, 6)  # Three output bits
assert all(sum(x >> j & 1 for x in star) == 1 for j in range(3))

sizes = Counter()
for cols in product(star, repeat=4):
    sizes[sum(not reduce(xor, (v for i, v in enumerate(cols) if s >> i & 1), 0)
              for s in range(16))] += 1
assert sizes == {4: 14, 8: 2}

q0 = F(zero_sum(good, 6), 6**6)  # Full outside clique on four vertices
bad_pair = q0 * F(zero_sum(star, 4), 2**4)
iid_pair = q0 * F(zero_sum(good, 4), 6**4)
assert (bad_pair, iid_pair) == (F(61, 972), F(427, 26244))
assert sum(a ^ b ^ c == 0 for a, b, c in product((1, 6), (2, 5), (3, 4))) == 4
print(sizes, bad_pair, iid_pair)
