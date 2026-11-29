from collections import Counter
from itertools import combinations
from math import comb

def graph_forms(r, edges, switches=True):
    # A check is (mask of fixed bits, required ones).
    a, b = [0]*r, [0]*r
    n = 0
    for i, j in combinations(range(r), 2):
        if (i, j) not in edges:
            bit = 1 << n
            a[i] |= bit
            a[j] |= bit
            b[j] |= bit
            n += 1
    if switches:
        for i in range(r):
            a[i] |= 1 << n
            n += 1
    return n, list(zip(a, b))

def scan(n, checks):
    H, Z = Counter(), Counter()
    tagged = [(a, b, i*n) for i, (a, b) in enumerate(checks)]
    for x in range(1 << n):
        values = [((x & a) ^ b) << shift for a, b, shift in tagged]
        Z[sum(1 << i for i, v in enumerate(values) if v == 0)] += 1
        H.update(Counter(values).values())
    return H, Z

def verify_graph(r, edges, switches):
    n, checks = graph_forms(r, edges, switches)
    H, Z = scan(n, checks)
    cliques = {}
    for S in range(1 << r):
        vertices = [i for i in range(r) if S >> i & 1]
        is_clique = all(e in edges for e in combinations(vertices, 2))
        got = sum(cnt for T, cnt in Z.items() if T & S == S)
        if is_clique:
            fixed = sum(checks[i][0].bit_count() for i in vertices)
            cliques[S] = 1 << (n-fixed)
        assert got == cliques.get(S, 0)
    assert set(Z) <= set(cliques)
    if switches:
        assert set(Z) == set(cliques)
    assert max(H, default=0) == max(S.bit_count() for S in cliques)
    for k in range(2, r+1):
        assert H[k] == sum(cnt for S, cnt in Z.items() if S.bit_count() == k)
        assert sum(comb(j, k)*cnt for j, cnt in H.items() if j >= k) == sum(
            cnt for S, cnt in cliques.items() if S.bit_count() == k)
    assert sum(j*cnt for j, cnt in H.items()) == r*(1 << n)

graphs = 0
for r in range(6):
    pairs = list(combinations(range(r), 2))
    for bits in range(1 << len(pairs)):
        edges = {e for j, e in enumerate(pairs) if bits >> j & 1}
        for switches in (False, True):
            verify_graph(r, edges, switches)
        graphs += 1
print("labeled graphs checked, with and without switches:", graphs)

n, forms = graph_forms(3, {(0,1)})
assert scan(n, forms)[0][2] == 2
n, forms = graph_forms(3, {(0,1), (0,2), (1,2)}, switches=False)
assert scan(n, forms)[0] == Counter({3:1})

def cnf_forms(n, clauses, sentinels):
    guard = 1 << n
    checks = [(guard, 0)]*sentinels
    for clause in clauses:
        pos = neg = 0
        for lit in clause:
            bit = 1 << (abs(lit)-1)
            if lit > 0:
                pos |= bit
            else:
                neg |= bit
        if (pos & neg) == 0:
            checks.append((pos | neg | guard, neg))
    return n+1, checks

def verify_cnf(n, clauses):
    count = sum(all(any(bool(x & (1 << (abs(i)-1))) == (i > 0)
                        for i in c) for c in clauses) for x in range(1 << n))
    for k in (2, 3):
        H, _ = scan(*cnf_forms(n, clauses, k))
        assert H[k] == count
        H, _ = scan(*cnf_forms(n, clauses, k-1))
        assert sum(h for j, h in H.items() if j >= k) == (1 << n)-count

pool = [(), (1,), (-1,), (2,), (-2,)] + [(i,j) for i in (1,-1) for j in (2,-2)]
for mask in range(1 << len(pool)):
    verify_cnf(2, [c for i, c in enumerate(pool) if mask >> i & 1])
verify_cnf(2, [(1,-1), (-2,-2)])
print("CNFs checked:", (1 << len(pool)) + 1)
