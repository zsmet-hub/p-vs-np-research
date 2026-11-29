from collections import Counter
from itertools import combinations

def lift(r, edges, k):
    return {(i, j) for i, j in combinations(range(r*k), 2)
            if i//r < j//r and i%r < j%r and (i%r, j%r) in edges}

def make_forms(R, edges, balance=True):
    a, b = [0]*R, [0]*R
    n = 0
    for i, j in combinations(range(R), 2):
        if (i, j) in edges:
            continue
        bit = 1 << n
        a[i] |= bit
        a[j] |= bit
        b[j] |= bit
        n += 1
    D = 1 + max(mask.bit_count() for mask in a)
    for i, mask in enumerate(a):
        p = D - mask.bit_count() if balance else 1
        a[i] |= ((1 << p) - 1) << n
        n += p
    return n, list(zip(a, b)), D

def count_in_cube(n, forms):
    # State is the set of forms still able to have zero output.
    R = len(forms)
    states = Counter({(1 << R)-1: 1})
    for j in range(n):
        bit = 1 << j
        kill0 = sum(1 << i for i, (a, b) in enumerate(forms) if b & bit)
        kill1 = sum(1 << i for i, (a, b) in enumerate(forms) if (a ^ b) & bit)
        nxt = Counter()
        for S, count in states.items():
            nxt[S & ~kill0] += count
            nxt[S & ~kill1] += count
        states = nxt
    H = Counter()
    for S, count in states.items():
        size = S.bit_count()
        if size:
            H[size] += count
        if size < R:
            H[1] += (R-size)*count
    assert sum(states.values()) == 1 << n
    assert sum(j*c for j, c in H.items()) == R << n
    return H, states

def brute(n, forms):
    H = Counter()
    for x in range(1 << n):
        outputs = Counter(((x & a) ^ b) << (i*n)
                          for i, (a, b) in enumerate(forms))
        H.update(outputs.values())
    return H

cases = 0
for r in range(1, 5):
    pairs = list(combinations(range(r), 2))
    for mask in range(1 << len(pairs)):
        edges = {e for j, e in enumerate(pairs) if mask >> j & 1}
        for k in range(1, r+1):
            R = r*k
            E = lift(r, edges, k)
            n, forms, D = make_forms(R, E)
            assert all(a.bit_count() == D for a, _ in forms)
            for i, j in combinations(range(R), 2):
                a, b = forms[i]
                c, d = forms[j]
                assert (a & c & (b ^ d) == 0) == ((i, j) in E)

            c = sum(all(e in edges for e in combinations(C, 2))
                    for C in combinations(range(r), k))
            H, Z = count_in_cube(n, forms)
            assert max(H) <= k
            if k == 1:
                assert H[1] == c*(1 << n)
            else:
                top = {sum(1 << i for i in C)
                       for C in combinations(range(R), k)
                       if all(e in E for e in combinations(C, 2))}
                observed = {S: v for S, v in Z.items() if S.bit_count() == k}
                assert observed == dict.fromkeys(top, 1 << (n-k*D))
                assert H[k] == c*(1 << (n-k*D))
            if r <= 2:
                assert H == brute(n, forms)
            cases += 1

E = lift(3, {(0,1), (0,2), (1,2)}, 2)
n, forms, D = make_forms(6, E, balance=False)
_, Z = count_in_cube(n, forms)
assert sorted(v for S, v in Z.items() if S.bit_count() == 2) == [512,512,1024]
n, forms, D = make_forms(6, E)
H, _ = count_in_cube(n, forms)
assert (n, D, H[2]) == (24, 6, 12288)

for edges in (set(), {(0,1)}):
    E = lift(2, edges, 2) | {(4,5)}
    n, forms, D = make_forms(6, E)
    H, _ = count_in_cube(n, forms)
    assert max(H) == 2 and H[2] == (1 + len(edges))*(1 << (n-2*D))

print(cases, "graph/parameter instances passed, plus padding and exact-bound controls")
