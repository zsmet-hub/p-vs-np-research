"""Exact counts through a supplied binary uniform-label tree and cut-space pruning."""
from itertools import combinations
from random import Random
from time import perf_counter
from collections import defaultdict
from colored_type_quadratics import syndrome,twins

class Basis:
    def __init__(self,ls=()):
        self.b={}
        for x in ls:
            x=self.reduce(x)
            if x: self.b[x.bit_length()]=x
    def reduce(self,x):
        while x and x.bit_length() in self.b:
            x^=self.b[x.bit_length()]
        return x
    @property
    def rank(self):
        return len(self.b)

def make(leaves,draw,rng=None):
    if len(leaves)==1: return leaves[0]
    k=len(leaves)//2 if rng is None else rng.randrange(1,len(leaves))
    return (make(leaves[:k],draw,rng),make(leaves[k:],draw,rng),draw())

def getcolors(T,n):
    C=[[0]*n for _ in range(n)]
    def walk(t):
        if isinstance(t,int): return [t]
        l,r,g=t
        A,B=walk(l),walk(r)
        for a in A:
            for b in B:
                C[a][b]=C[b][a]=g
        return A+B
    walk(T)
    return C

def rank_count(T,C):
    n=len(C)
    allpairs=list(combinations(range(n),2))
    k=joint=prune=0
    def walk(t):
        nonlocal k,joint,prune
        if isinstance(t,int): return {t},{(0,0):1,(1,0):1}
        l,r,c=t
        ls,L=walk(l);rs,R=walk(r);S=ls|rs
        assert all(C[v][w]==c for v in ls for w in rs)
        inner=[C[a][b] for a,b in allpairs if a in S and b in S]
        rest=[C[a][b] for a,b in allpairs if not (a in S and b in S)]
        ext=[C[a][b] for a,b in allpairs if a not in S and b not in S]
        U=Basis(inner)
        Vs=[Basis(ext),Basis(rest)]
        ds=[U.rank+V.rank-Basis([*inner,*V.b.values()]).rank for V in Vs]
        assert 0<=ds[1]-ds[0]<=1
        k=max(k,*ds)
        D=defaultdict(int)
        for (i,a),na in L.items():
            for (j,b),nb in R.items():
                par=i^j; z=a^b^(c if i and j else 0)
                joint+=1
                if not Vs[par].reduce(z):
                    D[par,z]+=na*nb
                else: prune+=1
        assert len(D)<=sum(1<<q for q in ds)
        return S,D
    _,D=walk(T)
    return sum(D.values()),k,joint,prune

def compress(T):
    n=len(T); Q=list(range(n))
    # Return a tree from greedy contraction of twins, when exists.
    reps=list(range(n))
    while len(reps)>1:
        uv=next(((i,j) for i,j in combinations(range(len(reps)),2)
                 if all(T[reps[i]][w]==T[reps[j]][w]
                        for w in reps if w not in {reps[i],reps[j]})),None)
        if uv is None: return None
        i,j=uv
        Q[i]=(Q[i],Q[j],T[reps[i]][reps[j]])
        Q.pop(j); reps.pop(j)
    return Q[0]

if __name__=="__main__":
    t=perf_counter(); rg=Random(2027)
    runs=join=pruned=0; maxk=0
    for n in range(2,13):
        for _ in range(20):
            qr=rg.randrange(1,7)
            T=make(list(range(n)),lambda:rg.randrange(1<<qr),rg)
            C=getcolors(T,n)
            expected=sum(not syndrome(C,[i for i in range(n) if (s>>i)&1]) for s in range(1<<n))
            for W in [T,compress(C)]:
                assert W is not None and getcolors(W,n)==C
                count,k,j,p=rank_count(W,C)
                assert count==expected
                maxk=max(maxk,k);join+=j;pruned+=p;runs+=1
    n=64; I=iter(1<<i for i in range(n-1)); T=make(list(range(n)),lambda:next(I)); C=getcolors(T,n)
    assert rank_count(T,C)[:2]==(n+1,0)
    assert len(twins(C))==n//2
    assert compress([[0,1,2],[1,0,3],[2,3,0]]) is None
    print(f"{runs} counts, maxk {maxk}, {join} join pairs, {pruned} pruned; n=64 k=0 global rank=63; {perf_counter()-t:.3f} s")
