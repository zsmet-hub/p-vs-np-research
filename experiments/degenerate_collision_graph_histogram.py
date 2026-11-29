from collections import Counter
from itertools import combinations
from random import Random

# A form is (binary row masks, packed offset, positive weight).
def solutions(forms, C, n):
    a, b, _ = forms[C[0]]
    pivots = {}
    linear = (1 << n) - 1
    for i in C[1:]:
        c, e, _ = forms[i]
        for j, (u, v) in enumerate(zip(a, c)):
            row = u ^ v ^ ((((b ^ e) >> j) & 1) << n)
            while row & linear:
                k = (row & linear).bit_length() - 1
                if k not in pivots:
                    pivots[k] = row
                    break
                row ^= pivots[k]
            else:
                if row:
                    return 0
    return 1 << (n - len(pivots))

def clique_hist(forms, n):
    R = len(forms)
    adj = [set() for _ in forms]
    for i, j in combinations(range(R), 2):
        if solutions(forms, (i, j), n):
            adj[i].add(j)
            adj[j].add(i)

    remaining = [s.copy() for s in adj]
    left = set(range(R))
    E, d = {}, 0
    while left:
        v = min(left, key=lambda i: (len(remaining[i]), i))
        later = sorted(remaining[v])
        d = max(d, len(later))
        for k in range(len(later) + 1):
            for S in combinations(later, k):
                if all(j in adj[i] for i, j in combinations(S, 2)):
                    C = tuple(sorted((v,) + S))
                    E[C] = solutions(forms, C, n)
        left.remove(v)
        for u in later:
            remaining[u].remove(v)

    links = [[] for _ in forms]
    for C in E:
        if len(C) > 1:
            for i, v in enumerate(C):
                links[v].append((C, C[:i] + C[i+1:]))
    for stage in links:
        for source, target in stage:
            E[target] -= E[source]
            assert E[target] >= 0

    H = Counter()
    for C, count in E.items():
        if count:
            H[sum(forms[i][2] for i in C)] += count
    assert sum(j*c for j, c in H.items()) == (1 << n)*sum(w for _, _, w in forms)
    return H, d, len(E)

def brute(forms, n):
    H = Counter()
    for x in range(1 << n):
        fibers = Counter()
        for rows, b, w in forms:
            y = b ^ sum(((a & x).bit_count() & 1) << j for j, a in enumerate(rows))
            fibers[y] += w
        H.update(fibers.values())
    return H

def path(ws):
    return [(tuple(((i ^ (i+1)) >> j & 1) << i for j in range(len(ws).bit_length())),
             i, w) for i, w in enumerate(ws)]

def path_formula(ws):
    n = len(ws)
    H = Counter({j: c << n for j, c in Counter(ws).items()})
    edge_count = 1 << (n-2)
    for a, b in zip(ws, ws[1:]):
        H[a+b] += edge_count
        H[a] -= edge_count
        H[b] -= edge_count
    return Counter({j: c for j, c in H.items() if c})

ws = (1,2,1,3,5,2,4)
H, d, cliques = clique_hist(path(ws), len(ws))
assert (d, cliques) == (1, 13)
assert H == brute(path(ws), len(ws)) == path_formula(ws)
print("weighted path", dict(sorted(H.items())))

ws = [1 + i % 5 for i in range(64)]
ws[0] = 1 << 80
F = path(ws)
assert solutions([(a,0,w) for a, _, w in F], tuple(range(64)), 64) == 1
assert clique_hist(F, 64) == (path_formula(ws), 1, 127)

bad = [((4,),0,2), ((5,),0,3), ((6,),0,5), ((7,),1,4)]
assert all(solutions(bad, C, 3) == 2 for C in combinations(range(4), 3))
assert solutions(bad, (0,1,2,3), 3) == 0
assert clique_hist(bad, 3) == (brute(bad, 3), 3, 15)

tagged = [(a+(0,), b, w) for a, b, w in bad]
mixed = tagged + [((4,0),2,7), ((4,0),2,11)]
merged = tagged + [((4,0),2,18)]
H, d, cliques = clique_hist(mixed, 3)
assert (d, cliques) == (3, 18)
assert H == brute(mixed, 3) == clique_hist(merged, 3)[0]
assert H == brute(bad, 3) + Counter({18:8})

rng = Random(819)
for _ in range(200):
    n, m = rng.randrange(5), rng.randrange(4)
    F = [(tuple(rng.randrange(1 << n) for _ in range(m)),
          rng.randrange(1 << m), rng.randrange(1, 12))
         for i in range(rng.randrange(1, 9))]
    assert clique_hist(F, n)[0] == brute(F, n)
print("rank-64, impossible clique, duplicates, components, and 200 controls passed")
