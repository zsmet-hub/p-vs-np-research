"""Standalone check of the exceptional-row residual DP."""
from collections import Counter
from functools import reduce
from operator import xor


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def restrict(a, rows, S):
    constant, linear, pair = 0, [0] * a, Counter()
    for r, row in enumerate(rows):
        for i, j in row:
            bit = 1 << r
            if j < a:
                pair[i, j] ^= bit
            elif i < a and j in S:
                linear[i] ^= bit
            elif i in S and j in S:
                constant ^= bit
    return constant, linear, pair


def count(a, core, E, S=()):
    g, L, Q = restrict(a, core, S)
    c0, F, B = restrict(a, E, S)
    heads, terminal = [0] * a, 0
    for r, row in enumerate(core):
        heads_in_row = {j for i, j in row if j < a}
        if heads_in_row:
            j, = heads_in_row
            assert all(i == j for i, y in row if i < a <= y)
            heads[j] |= 1 << r
        else:
            terminal |= 1 << r

    k = len(E)
    advance = [(L[i] & terminal) ^ reduce(xor, (Q[i,j] for j in range(i+1,a)), 0)
               for i in range(a)]
    push = [sum(B[i,j] << (k*j) for j in range(i+1,a)) for i in range(a)]
    states = {(0, 0, c0): 1}
    live = terminal | sum(heads)
    profile, sizes, boundary = [0], [1], 0
    for j, head in enumerate(heads):
        live ^= head
        mask = (1 << (k*a)) - (1 << (k*(j+1)))
        boundary = max(boundary, rank(u & mask for u in push[:j+1]))
        gamma = rank((q & live) | ((u & mask) << len(core))
                     for q, u in zip(advance[:j+1], push))
        nxt = Counter()
        for (q, u, c), ways in states.items():
            q0, u0 = q & live, u & mask
            if not g & head:
                nxt[q0, u0, c] += ways
            if not (g ^ q ^ L[j]) & head:
                induced = (u >> (k*j)) & ((1 << k) - 1)
                nxt[q0 ^ advance[j], u0 ^ push[j], c ^ F[j] ^ induced] += ways
        states = nxt
        profile.append(gamma)
        sizes.append(len(states))
        assert len(states) <= 1 << (k + gamma)
    return states.get((g & terminal, 0, 0), 0), boundary, profile, sizes


def valid(rows, selected):
    return all(sum(i in selected and j in selected for i, j in row) % 2 == 0
               for row in rows)


def brute(a, rows, S=(), prefix=()):
    d = len(prefix)
    return sum(valid(rows, set(S) | {i for i, b in enumerate(prefix) if b}
                     | {d+j for j in range(a-d) if v >> j & 1})
               for v in range(1 << (a-d)))


if __name__ == "__main__":
    for r, split in ((2, True), (8, True), (64, False)):
        E = [[(i,r+i) if split else (2*i,2*i+1) for i in range(r)]]
        total, sigma, _, sizes = count(2*r, [], E)
        assert total == 2**r + (2**r-1)*2**(r-1)
        assert sigma == (r if split else 1)
        if split:
            assert sizes[r] == 1 << r
        print("matching", r, "boundary", sigma, "peak", max(sizes))
    E = [[(0,2),(1,3)]]
    assert [brute(4,E,prefix=p) for p in ((0,0),(1,0))] == [4,2]

    H = [[(0,1),(1,4)],[(0,2),(1,2)],[(0,3),(1,3),(2,3),(3,4)],
         [(0,4),(1,4),(2,4),(3,4)]]
    E = [[(0,2),(0,3),(1,3)]]
    assert [brute(4,H+E,(4,),p) for p in ((0,0),(1,1))] == [2,1]
    assert sum(count(4,H,E,S)[0] for S in ((),(4,))) == 8
    assert all(count(4,H,E,S)[0] == brute(4,H+E,S) for S in ((),(4,)))

    h, u, p = [(0,1)], [(1,4)], [(0,4)]
    E = [[(0,2),(1,2),(0,3),(1,3)]]
    shared = count(4,[h,u,p],E,(4,))
    shifted = count(4,[h,h+u,p+u],E,(4,))
    assert shared[0] == shifted[0] == brute(4,[h,u,p]+E,(4,)) == 4
    assert shared[2][2] == 2 and shifted[2][2] == 1
    print("parity counterexamples and joint-rank alignment verified")
