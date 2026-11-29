"""Count and find extra roots across vector-coloured twin types."""
from collections import defaultdict
from itertools import combinations
from math import comb
from random import Random
from time import perf_counter

def twins(C):
    n=len(C)
    left=set(range(n)); groups=[]
    while left:
        i=min(left)
        B=sorted(j for j in left if j==i or all(C[i][k]==C[j][k] for k in range(n) if k not in (i,j)))
        groups.append(B); left.difference_update(B)
    return groups

def syndrome(C,S):
    r=0
    for i,j in combinations(S,2):
        r ^= C[i][j]
    return r

def affine(cols,r):
    # One solution and, if any, one nonzero null vector.
    basis={}
    dependency=0
    for i,z in cols:
        m=1<<i
        while z and z.bit_length() in basis:
            p,c=basis[z.bit_length()]
            z^=p; m^=c
        if z:
            basis[z.bit_length()]=z,m
        else:
            dependency=m
    m=0
    while r and r.bit_length() in basis:
        p,c=basis[r.bit_length()]
        r^=p; m^=c
    return None if r else (m,dependency)

def solve(C,need_count=True):
    B=twins(C); t=len(B); n=len(C)
    W=[len(g) for g in B]
    inner=[C[g[0]][g[1]] if w>=2 else 0 for g,w in zip(B,W)]
    cnt=[]
    if need_count:
        for w in W:
            a=[0]*4
            for k in range(w+1):
                a[k%4]+=comb(w,k)
            cnt.append(a)
    witness=next((g[:4] for g in B if len(g)>=4),None)
    if witness is not None and not need_count:
        return witness,None
    total=0
    for pp in range(1<<t):
        chosen=[B[i][0] for i in range(t) if pp>>i&1]
        target=syndrome(C,chosen)
        ps=[pp>>i&1 for i in range(t)]
        if witness is None:
            sub=affine([(i,z) for i,z in enumerate(inner) if W[i]>=ps[i]+2],target)
            if sub is not None:
                h,dep=sub
                if len(chosen)<2 and not h:
                    h=dep
                if h or len(chosen)>=2:
                    witness=[v for i,g in enumerate(B) for v in g[:ps[i]+2*(h>>i&1)]]
                    if not need_count:
                        return witness,None
        if need_count:
            dp={0:1}
            for i,z in enumerate(inner):
                nxt=defaultdict(int)
                for v,num in dp.items():
                    for h in (0,1):
                        w=cnt[i][ps[i]+2*h]
                        if w:
                            nxt[v^(z if h else 0)]+=num*w
                dp=nxt
            total+=dp.get(target,0)
    return witness,total-(n+1) if need_count else None

def make(W,rng,m):
    cols=[[rng.randrange(1<<m) for j in range(i+1)] for i in range(len(W))]
    typ=[i for i,w in enumerate(W) for _ in range(w)]
    rng.shuffle(typ); n=len(typ)
    return [[cols[max(i,j)][min(i,j)] if x!=y else 0 for y,j in enumerate(typ)] for x,i in enumerate(typ)]

if __name__=="__main__":
    t=perf_counter(); rng=Random(3821)
    samples=units=0
    for _ in range(320):
        W=[rng.randrange(1,6) for _ in range(rng.randrange(5))]
        if sum(W)>12: continue
        C=make(W,rng,rng.randrange(1,9)); N=len(C)
        possible=[]
        for x in range(1<<N):
            units+=1
            if x.bit_count()<2: continue
            s=[i for i in range(N) if x>>(i)&1]
            if not syndrome(C,s): possible.append(s)
        sol,c=solve(C)
        assert c==len(possible) and (sol is None if not possible else sorted(sol) in possible)
        w,_=solve(C,False)
        assert (w is None if not possible else sorted(w) in possible)
        samples+=1
    print(f"{samples} coloured systems, {units} assignments scanned, {perf_counter()-t:.3f} s")
