"""Exact small homogeneous-module refinement control after quotienting by one label."""
from random import Random
from time import perf_counter
from colored_module_rank import Basis

def solve(n, U, W, c):
    paircols=[]
    F=(1<<n)-1
    k={}
    proxy={}
    pivot=1<<(c.bit_length()-1) if c else 0
    def pi(z):
        return z^c if pivot&z else z
    def dim(A,B):
        return Basis(A).rank+Basis(B).rank-Basis([*A,*B]).rank
    for I in range(1,F+1):
        h=I.bit_count()
        left=[z for i,s in enumerate(U) if I>>i&1 for z in s]
        right=[*W,*(z for i,s in enumerate(U) if not I>>i&1 for z in s)]
        L = left+([c] if h>=2 else [])
        R = right+([c] if I!=F else [])
        k[I]=dim(L,R)
        proxy[I]=dim([pi(x) for x in left],[pi(x) for x in right])
        offset=int(bool(c) and (not Basis(W).reduce(c) if I==F else
                                h>=2 or not Basis(left).reduce(c)))
        assert k[I]==proxy[I]+offset
        if I!=F and h>=2: paircols.append(I)
    opt={}
    relax={}
    ext_minmax={}
    F0=max(k[I] for I in [F,*(1<<i for i in range(n))])
    def combine(table,I,wi):
        if I.bit_count()==1:
            return wi
        low=I&-I
        J=(I-1)&I
        best=float("inf")
        while J:
            if J&low:
                best=min(best,max(wi,table[J],table[I^J]))
            J=(J-1)&I
        return best
    for I in range(1,F+1):
        opt[I]=combine(opt,I,k[I])
        relax[I]=combine(relax,I,proxy[I])
        ext_minmax[I]=combine(ext_minmax,I,proxy[I] if I in paircols else -1)
    assert relax[F]<=opt[F]<=relax[F]+bool(c)
    assert opt[F]==max(F0,ext_minmax[F]+bool(c))
    return F,opt[F]-relax[F]

if __name__=="__main__":
    rng=Random(23637)
    ncases=ncuts=gaps=0
    t=perf_counter()
    for n in range(2,9):
        for j in range(36):
            U=[[rng.randrange(32) for _ in range(rng.randrange(4))] for _ in range(n)]
            W=[rng.randrange(32) for _ in range(rng.randrange(4))]
            c=0 if j%4==0 else rng.randrange(1,32)
            x,g=solve(n,U,W,c)
            ncases+=1; ncuts+=x; gaps+=g
    assert gaps
    print(f"{ncases} systems, {ncuts} cuts, additive-one gaps {gaps}, {perf_counter()-t:.3f} s")
