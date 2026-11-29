"""Validate the subspace-arrangement reduction; no FPT finder implemented."""
from functools import lru_cache
from itertools import combinations
from random import Random
from time import perf_counter

from colored_module_rank import Basis
from vector_cut_quadratics import count, tree


def rank(vectors):
    return Basis(vectors).rank


def groups(C, owner):
    n = len(C)
    colors = max(c.bit_length() for row in C for c in row)
    G = [[1 << i] + [
        sum(((c >> j) & 1) << v for v, c in enumerate(C[i]))
        for j in range(colors)
    ] for i in range(n)]
    H = [[] for _ in C]
    for i, j in combinations(range(n), 2):
        H[owner[i, j]].append(C[i][j])
    return G, H, [g + [h << n for h in hs] for g, hs in zip(G, H)]


def metrics(C, A, owner, data):
    n = len(C)
    G, H, F = data
    B = ((1 << n) - 1) ^ A
    I = [i for i in range(n) if A >> i & 1]
    J = [j for j in range(n) if B >> j & 1]
    m = max(1, max(c.bit_length() for row in C for c in row))

    def span(groups, indices):
        return rank(v for i in indices for v in groups[i])

    def lam(groups):
        return span(groups, I) + span(groups, J) - span(groups, range(n))

    def ell(left, right):
        return rank(sum(C[i][j] << (m * s) for s, j in enumerate(right)) for i in left)

    ea, eb = ell(I, J), ell(J, I)
    u = [C[i][j] for i, j in combinations(I, 2)]
    v = [C[i][j] for i, j in combinations(J, 2)]
    x = [C[i][j] for i in I for j in J]
    z = rank(u+v+x)
    ka, kb = rank(u)+rank(v+x)-z, rank(v)+rank(u+x)-z
    mu, crossing, width = lam(H), rank(x), lam(F)
    assert span(G, I) == len(I)+eb and span(G, J) == len(J)+ea
    assert lam(G) == ea+eb and width == ea+eb+mu
    assert abs(ka-mu) <= crossing <= ea*eb and abs(kb-mu) <= crossing
    assert width <= max(ea+ka, eb+kb)**2 + 2*max(ea+ka, eb+kb)
    assert max(ea+ka, eb+kb) <= width+width**2//4
    return width, ea+ka, eb+kb, ea, eb, crossing


def optimize(n, edge_width):
    """Small exponential control, not the cited synthesis algorithm."""
    @lru_cache(None)
    def rec(A):
        w = edge_width[A]
        if not A & (A-1):
            return w, A.bit_length()-1
        bit = A & -A
        S = (A-1) & A
        best = None
        while S:
            if S & bit:
                a, left = rec(S)
                b, right = rec(A ^ S)
                cost = max(w, a, b)
                if best is None or cost < best[0]:
                    best = cost, (left, right)
            S = (S-1) & A
        return best
    return rec((1 << n)-1)


if __name__ == "__main__":
    start = perf_counter()
    rng = Random(40708)
    cuts = opt_checks = 0
    for n in range(2, 9):
        pairs = list(combinations(range(n), 2))
        for sample in range(12):
            m = rng.randint(1, 8)
            C = [[0]*n for _ in range(n)]
            for i, j in pairs:
                C[i][j] = C[j][i] = rng.randrange(1 << m) if sample % 3 == 0 or rng.random() < .3 else 0
            for orientation in range(3):
                owner = {(i, j): (i, j)[0 if orientation == 0 else 1 if orientation == 1 else rng.randrange(2)]
                         for i, j in pairs}
                data = groups(C, owner)
                M = [metrics(C, A, owner, data) for A in range(1 << n)]
                cuts += len(M)
                K, T = optimize(n, [q[0] for q in M])
                w, _ = optimize(n, [max(q[1:3]) for q in M])
                ans, achieved, *_ = count(C, T)
                assert K <= w*w+2*w and achieved <= K+K*K//4
                truth = 0
                for A in range(1 << n):
                    s = 0
                    for i, j in pairs:
                        if A >> i & 1 and A >> j & 1:
                            s ^= C[i][j]
                    truth += not s
                assert ans == truth
                opt_checks += 1

    n = 64
    C = [[0]*n for _ in range(n)]
    for j in range(1, n):
        C[0][j] = C[j][0] = 1 << (j-1)
    T = 0
    for j in range(1, n):
        T = T, j
    star_answer, star_width, *_ = count(C, T)
    own = {(i, j): i for i, j in combinations(range(n), 2)}
    cut_center = metrics(C, 1, own, groups(C, own))
    assert star_width == 1 and max(cut_center[1:3]) == n-1
    assert star_answer == (1 << (n-1))+1

    p, q = 5, 7
    n = p+q
    C = [[0]*n for _ in range(n)]
    for i in range(p):
        for j in range(q):
            C[i][p+j] = C[p+j][i] = 1 << (i*q+j)
    own = {(i, j): i for i, j in combinations(range(n), 2)}
    assert metrics(C, (1 << p)-1, own, groups(C, own))[3:] == (p,q,p*q)
    print(f"{cuts} cut identities; {opt_checks} exact small width/solver controls; "
          f"64-star rooted width {int(star_width)}, every symmetric width >= {cut_center[2]}, "
          f"count {star_answer}; sharp crossing rank {p*q}; {perf_counter()-start:.3f} s")
