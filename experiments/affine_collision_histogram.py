from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import comb
from operator import xor

N, m = 4, 3
maps = ((1, 1, 2, 4), (3, 2, 5, 1))
sizes, group = (4, 2), (0, 0, 0, 0, 1, 1)
pair = {(0, 0): 1, (1, 1): 2, (0, 1): 3}

def xors(values):
    return reduce(xor, values, 0)

def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    return len(pivots)

def collisions(forms):
    base, shift, _ = forms[0]
    rows = [sum((((a ^ b) >> j) & 1) << i for i, (a, b) in enumerate(zip(base, cols)))
            | ((((shift ^ off) >> j) & 1) << N)
            for cols, off, _ in forms[1:] for j in range(m)]
    r = rank(row & ((1 << N)-1) for row in rows)
    return 1 << (N-r) if rank(rows) == r else 0

buckets = [[sum(comb(h, k) for k in range(r, h+1, 4)) for r in range(4)]
           for h in sizes]
forms = []
for r, s in product(range(4), repeat=2):
    weight = buckets[0][r] * buckets[1][s]
    if weight:
        cols = tuple((a if r & 1 else 0) ^ (b if s & 1 else 0)
                     for a, b in zip(*maps))
        off = (1 if r >= 2 else 0) ^ (2 if s >= 2 else 0) ^ (3 if r & s & 1 else 0)
        forms.append((cols, off, weight))
assert len(forms) == 12 and sum(w for _, _, w in forms) == 64
assert collisions([(maps[0], 0, 1), (maps[0], 1, 1)]) == 0

E = [0] + [collisions([f for i, f in enumerate(forms) if A >> i & 1])
           for A in range(1, 1 << len(forms))]
for i in range(len(forms)):
    for A in range(1, len(E)):
        if not (A >> i & 1):
            E[A] -= E[A | (1 << i)]
exact = Counter()
for A, count in enumerate(E[1:], 1):
    assert count >= 0
    if count:
        exact[sum(w for i, (_, _, w) in enumerate(forms) if A >> i & 1)] += count

brute = Counter()
for x in range(1 << N):
    values = [xors(v for j, v in enumerate(row) if x >> j & 1) for row in maps]
    shifts = Counter()
    for bits in product(range(2), repeat=len(group)):
        T = [i for i, b in enumerate(bits) if b]
        offset = xors(pair[group[i], group[j]] for i, j in combinations(T, 2))
        shifts[offset ^ xors(values[group[i]] for i in T)] += 1
    brute.update(shifts.values())

assert exact == brute and sum(j*c for j, c in exact.items()) == 1024
print(dict(sorted(exact.items())))
