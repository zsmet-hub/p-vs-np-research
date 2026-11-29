from collections import Counter
from itertools import combinations, product

def value(mask, columns):
    out = 0
    for edge, column in columns:
        if mask & edge == edge:
            out ^= column
    return out

def edge(i, j):
    return (1 << i) | (1 << j)

hist = {False: Counter(), True: Counter()}
for c0, c1, a, b, d in product(range(1, 7), repeat=5):
    cross = {(0, 1): a, (0, 2): b, (1, 2): d}
    quotient = [(edge(i, j), w) for (i, j), w in cross.items()]
    original = [(edge(i, j), (c0, c1)[i//2] if i//2 == j//2
                 else cross[i//2, j//2]) for i, j in combinations(range(5), 2)]
    roots = {s for s in range(32) if value(s, original) == 0}
    assert all(s.bit_count() != 2 for s in roots)
    sums = [0, c0, c1, c0 ^ c1]
    lifts = [2**(y & 3).bit_count() * sum(
        not (t & y) and sums[t] == value(y, quotient) for t in range(4))
        for y in range(8)]
    dependent = c0 == c1
    assert sum(lifts) == len(roots)
    assert sum(lifts[y] for y in (0, 1, 2, 4)) == 6 + 2*dependent
    assert (15 in roots) == dependent
    extra = len(roots) - 6
    assert extra == 2*(b == c1) + 2*(d == c0) + 4*(a ^ b ^ d == 0) + 2*dependent
    hist[dependent][extra] += 1
assert sum(hist[False].values()) == 6480
assert sum(hist[True].values()) == 1296
for dependent, counts in hist.items():
    print("dependent" if dependent else "independent", dict(sorted(counts.items())))

# Uniform quotient with fixed independent internal columns (1, 2).
first = second = 0
for cols in product(range(8), repeat=3):
    q = list(zip((3, 5, 6), cols))
    w = sum(not (t & y) and t == value(y, q)
            for y in (3, 5, 6, 7) for t in range(4))
    first += w
    second += w*(w-1)
assert (first, second) == (6*64, 26*8)

