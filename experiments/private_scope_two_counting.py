"""Integer Fourier and row-splitting checks for scope-two zero-target counts."""
from collections import Counter
from itertools import combinations
from random import Random


def split(n, edges):
    next_row = 0
    endpoints = [[] for _ in range(n)]
    broken = []
    for i,j in edges:
        broken.append((next_row, next_row+1))
        endpoints[i].append(next_row)
        endpoints[j].append(next_row+1)
        next_row += 2
    chains = [(i,j) for path in endpoints for i,j in zip(path,path[1:])]
    return next_row, broken, chains


def raw(edges, linked=()):
    dist = {0:1}
    for a,b in edges:
        nxt = Counter()
        for x,w in dist.items():
            nxt[x] += 2*w
            nxt[x ^ (1 << a)] += w
            nxt[x ^ (1 << b)] += w
        dist = nxt
    for a,b in linked:
        nxt = Counter()
        for x,w in dist.items():
            nxt[x] += 2*w
            nxt[x ^ (1 << a) ^ (1 << b)] += 2*w
        dist = nxt
    return dist[0]


def raw_by_fourier(n, edges, L):
    numerator = 0
    for lam in range(1 << n):
        term = 1
        for i,j in edges:
            t = ((lam >> i) & 1) + ((lam >> j) & 1)
            term *= (4-2*t)**L
        numerator += term
    assert numerator % (1 << n) == 0
    return numerator >> n


def recover(n, edges, L, cnt):
    z, rem = divmod(cnt << n, 1 << (L*len(edges)))
    assert not rem
    base = 1 << L
    out = 0
    for _ in range(len(edges)+1):
        z,c = divmod(z,base)
        out += c
    assert z == 0
    return out


def main():
    rng = Random(51841)
    for n in range(1,8):
        for _ in range(26):
            es = [e for e in combinations(range(n),2) if rng.randrange(2)]
            count = sum(all(((s>>i)&(s>>j)&1)==0 for i,j in es) for s in range(1<<n))
            L = n+1
            N = raw_by_fourier(n, es, L)
            assert N == raw(es*L)
            assert count == recover(n, es, L, N)
    for n in range(1,6):
        for _ in range(10):
            es = [e for e in combinations(range(n),2) if rng.randrange(3)==0][:4]
            es = es*rng.randrange(1,3)
            rows, br, chain = split(n,es)
            assert max((sum(i in e for e in br+chain) for i in range(rows)),default=0)<=3
            assert raw(br,chain) == raw(es)*(1<<len(chain))
    print("182 exact Fourier/raw/radix checks, 50 exact row-splitting comparisons")


if __name__ == "__main__":
    main()
