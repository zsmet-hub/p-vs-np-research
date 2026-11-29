"""Small-field polar-rank screens; exact finite regression, not a solver."""
from itertools import combinations
from random import Random
from collections import Counter
from functools import lru_cache
from json import dumps


def rank(rows):
    piv={}
    for v in rows:
        while v:
            j=v.bit_length()-1
            if j not in piv:
                piv[j]=v
                break
            v^=piv[j]
    return len(piv)


def rows(n, word):
    a=[0]*n
    for b,(i,j) in enumerate(combinations(range(n),2)):
        if word>>b&1:
            a[i]|=1<<j
            a[j]|=1<<i
    return a


def xor(a,b):
    return tuple(x^y for x,y in zip(a,b,strict=True))


def rank_profiles(n,basis):
    instances=[(0,)*n]
    for v in basis:
        instances.extend(xor(u,v) for u in instances[:])
    return list(map(rank,instances))


def odd_matching(matrix):
    # Direct independent check of nonzero principal Pfaffians.
    @lru_cache(None)
    def rec(s):
        if not s: return 1
        b=s&-s
        x=b.bit_length()-1
        rest=s^b
        nexts=rest&matrix[x]
        out=0
        while nexts:
            c=nexts&-nexts
            out^=rec(rest^c)
            nexts^=c
        return out
    return rec


def verify():
    stats=Counter()
    for n in range(7):
        masks=tuple(tuple(sum(1<<j for j in t) for t in combinations(range(n),2*d))
                    for d in range(n//2+1))
        for v in range(1<<(n*(n-1)//2)):
            a=rows(n,v)
            r=rank(a)
            p=odd_matching(a)
            for d,cases in enumerate(masks):
                assert bool(any(p(s) for s in cases))==(r>=2*d)
                stats['principal_pfaffian_thresholds']+=1
            stats['alternate_matrices']+=1
    rng=Random(20261129)
    for _ in range(275):
        n,s=rng.randrange(2,9),rng.randrange(1,10)
        frames=[rows(n,rng.randrange(1<<(n*(n-1)//2))) for _ in range(s)]
        ranks=rank_profiles(n,frames)
        for d in range(1,n//2+1):
            high=[m for m,r in enumerate(ranks) if r>=2*d]
            if high:
                assert any(m.bit_count()<=d for m in high)
                assert len(high)*(1<<d)>=1<<s
            stats['space_thresholds']+=1
    for d in range(1,10):
        n=2*d
        frames=[]
        for j in range(d):
            a=[0]*n
            a[2*j]=1<<(2*j+1)
            a[2*j+1]=1<<(2*j)
            frames.append(a)
        r=rank_profiles(n,frames)
        assert [j for j,v in enumerate(r) if v==n]==[(1<<d)-1]
        stats['sharp_controls']+=1
    print(dumps(stats,sort_keys=True))


if __name__=='__main__':
    verify()
