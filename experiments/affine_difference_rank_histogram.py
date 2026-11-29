from collections import Counter
from functools import reduce
from itertools import product
from math import comb
from operator import xor
from random import Random

def basis(vectors):
    pivots, chosen = {}, []
    for j, v in enumerate(vectors):
        while v:
            k = v.bit_length() - 1
            if k not in pivots:
                pivots[k] = v
                chosen.append(j)
                break
            v ^= pivots[k]
    return chosen, pivots

def hist(forms, xs):
    result = Counter()
    for x in xs:
        fibers = Counter()
        for a, b, w in forms:
            value = reduce(xor, (v for j, v in enumerate(a) if x >> j & 1), b)
            fibers[value] += w
        result.update(fibers.values())
    return result

def stack(forms, n, m):
    return [sum(a[j] << (i*m) for i, (a, _, _) in enumerate(forms))
            for j in range(n)]

def compressed(forms, n, m):
    a0, b0, _ = forms[0]
    diff = [(tuple(x ^ y for x, y in zip(a, a0)), b ^ b0, w)
            for a, b, w in forms]
    J, _ = basis(stack(diff, n, m))
    _, pivots = basis(v for a, b, _ in diff for v in [b] + [a[j] for j in J])

    def project(v):
        return sum((v >> k & 1) << i for i, k in enumerate(pivots))

    small = [(tuple(project(a[j]) for j in J), project(b), w) for a, b, w in diff]
    counts = hist(small, range(1 << len(J)))
    return Counter({j: v << (n-len(J)) for j, v in counts.items()}), len(J), len(pivots)

def inversion(forms, n, m):
    R = len(forms)
    exact = [0] * (1 << R)
    for mask in range(1, 1 << R):
        a, b, _ = forms[(mask & -mask).bit_length() - 1]
        rows = [sum(((u ^ v) >> k & 1) << j for j, (u, v) in enumerate(zip(a, c)))
                | (((b ^ d) >> k & 1) << n)
                for i, (c, d, _) in enumerate(forms) if mask >> i & 1
                for k in range(m)]
        r = len(basis(v & ((1 << n)-1) for v in rows)[0])
        exact[mask] = (1 << (n-r)) if len(basis(rows)[0]) == r else 0
    for i in range(R):
        for mask in range(1, 1 << R):
            if not (mask >> i & 1):
                exact[mask] -= exact[mask | (1 << i)]
    result = Counter()
    for mask, count in enumerate(exact):
        if count:
            result[sum(w for i, (_, _, w) in enumerate(forms) if mask >> i & 1)] += count
    return result

A, B, common = (1,2,1,2,1), (2,1,2,1,2), (16,32,0,0,0)

def form(k, l, w):
    a = tuple(t ^ (u if k & 1 else 0) ^ (v if l & 1 else 0)
              for u, v, t in zip(A, B, common))
    b = 63 ^ ((comb(k,2) & 1)*4) ^ ((k*l & 1)*8) ^ ((comb(l,2) & 1)*3)
    return a, b, w

def residues(h):
    def mul(a, b):
        return [sum(a[i]*b[(j-i) % 4] for i in range(4)) for j in range(4)]

    w, b = [1,0,0,0], [1,1,0,0]
    while h:
        if h & 1:
            w = mul(w, b)
        h >>= 1
        if h:
            b = mul(b, b)
    return w

full = [form(sum(t[:4]), sum(t[4:]), 1) for t in product((0,1), repeat=6)]
types = [form(k, l, u*v) for (k, u), (l, v) in
         product(enumerate(residues(4)), enumerate(residues(2))) if u*v]
H, r, s = compressed(types, 5, 6)
assert len(full) == 64 and len(types) == 12
assert (r, s, len(basis(stack(types, 5, 6))[0])) == (2, 4, 4)
assert len(basis(stack([(A,0,1), (B,0,1)], 5, 6))[0]) == r
assert H == inversion(types, 5, 6) == hist(full, range(32))
assert sum(j*v for j, v in H.items()) == 64*32
print("type fixture", dict(sorted(H.items())))

flat = [((0,0),0,2), ((0,0),1,3), ((0,0),0,5)]
assert compressed(flat, 2, 1) == (Counter({3:4, 7:4}), 0, 1)
assert inversion(flat, 2, 1) == hist(flat, range(4)) == Counter({3:4, 7:4})

h = 4
line = [(tuple(t), 0, 1) for t in product((0,1), repeat=h)]
assert compressed(line, h, 1) == (Counter({16:1, 8:30}), h, 1)
assert hist(line, range(1 << h)) == Counter({16:1, 8:30})

rng = Random(819)
for _ in range(100):
    n, m, k = (rng.randrange(q) for q in (5, 4, 7))
    forms = [(tuple(rng.randrange(1 << m) for _ in range(n)),
              rng.randrange(1 << m), rng.randrange(1, 6))
             for _ in range(k+1)]
    assert compressed(forms, n, m)[0] == inversion(forms, n, m) == hist(forms, range(1 << n))

wrong = [(tuple(v & 3 for v in a), b & 3, w) for a, b, w in types]
assert hist(wrong, range(32)) != H
print("All controls passed")
