from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

# A check is (mask of coordinates, required ones).
def brute(n, forms):
    H = Counter()
    tagged = [(a, b, i*n) for i, (a, b) in enumerate(forms)]
    for x in range(1 << n):
        outputs = Counter(((x & a) ^ b) << s for a, b, s in tagged)
        H.update(outputs.values())
    return H

def convolution(n, forms):
    unary = Counter(forms)
    P = Counter({unary[0, 0]: 1})
    for i in range(n):
        bit = 1 << i
        Q = Counter()
        for s, c in P.items():
            Q[s + unary[bit, 0]] += c
            Q[s + unary[bit, bit]] += c
        P = Q
    H = Counter({s: c for s, c in P.items() if s})
    H[1] += sum((len(forms)-s)*c for s, c in P.items())
    return +H

width_one = 0
for n in range(4):
    pool = [(0,0)] + [(1 << i, b << i) for i in range(n) for b in (0,1)]
    for r in range(5):
        for forms in combinations_with_replacement(pool, r):
            assert convolution(n, forms) == brute(n, forms)
            width_one += 1
assert brute(1, [(1,0), (1,1)]) == Counter({1:4})
assert brute(3, [(3,3), (5,5)]) == Counter({1:14, 2:1})

def gadget(n, edges, k, copies=None):
    L = k+2 if copies is None else copies
    forms = []
    for u in range(n):
        for i, j in combinations(range(u*L, (u+1)*L), 2):
            a, b = 1 << i, 1 << j
            forms.extend(((a | b, a), (a | b, b)))
    for u, v in edges:
        for j in range(L):
            a = (1 << (u*L+j)) | (1 << (v*L+j))
            forms.append((a, a))
    forms.extend((3 << (n*L+2*j), 0) for j in range(k))
    assert len(set(forms)) == len(forms)
    assert all(a.bit_count() == 2 for a, _ in forms)
    return n*L+2*k, forms

assert brute(*gadget(1, [], 2, copies=3))[2] == 56

def count_is(n, edges):
    adj = [0]*n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i

    @lru_cache(None)
    def visit(S):
        if S == 0:
            return 1
        bit = S & -S
        rest = S ^ bit
        return visit(rest) + visit(rest & ~adj[bit.bit_length()-1])

    return visit((1 << n)-1)

checked = 0
for n in range(4):
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        E = [e for j, e in enumerate(pairs) if mask >> j & 1]
        edge_masks = [(1 << u) | (1 << v) for u, v in E]
        sizes = Counter(S.bit_count() for S in range(1 << n)
                        if all(S & e != e for e in edge_masks))
        total = sum(sizes.values())
        assert total == count_is(n, E)
        for k in range(1, 4 if n <= 2 else 3):
            N, forms = gadget(n, E, k)
            H = brute(N, forms)
            correction = 3*len(forms)*(1 << (N-2)) if k == 1 else 0
            assert H[k]-correction == total
            checked += 1

        t = n+2
        clones = [(u*t+i, v*t+j) for u,v in E for i in range(t) for j in range(t)]
        packed = count_is(n*t, clones)
        base = (1 << t)-1
        for j in range(n+1):
            assert packed % base == sizes[j]
            packed //= base
        assert packed == 0

weighted = Counter()
for x in range(8):
    fibers = Counter()
    for i, w in enumerate((1,2,3)):
        fibers[0 if x >> i & 1 else 1 << i] += w
    weighted.update(fibers.values())
assert weighted[3] == 2 + 4

print(width_one, "width-one cases and", checked, "width-two graph/bin cases passed")
