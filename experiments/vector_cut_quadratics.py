"""Exact supplied-cut-tree count for vector-valued quadratic edge labels."""
from itertools import combinations
from random import Random
from time import perf_counter
from colored_module_rank import Basis
from colored_type_quadratics import syndrome

def tree(A,rng=None):
    if len(A)==1: return A[0]
    h=rng.randrange(1,len(A)) if rng else len(A)//2
    return tree(A[:h],rng),tree(A[h:],rng)

def count(C,T,refine=True):
    n=len(C)
    mask=(1<<n)-1
    pairs=list(combinations(range(n),2))
    W=max([1]+[c.bit_length() for row in C for c in row])
    maxwidth=rows=pruned=0
    def visit(node):
        nonlocal maxwidth,rows,pruned
        if isinstance(node,int):
            v=node
            s=sum(c<<(W*j) for j,c in enumerate(C[v]))
            maxwidth=max(maxwidth,bool(s))
            return 1<<v,{(0,0):(1,0),(s,0):((1,1<<v) if s else (2,1<<v))} if s else {(0,0):(2,1<<v)}
        X,L=visit(node[0]); Y,R=visit(node[1]); A=X|Y
        B=mask^A
        ext=[C[i][j] for i,j in pairs if (B>>i&1) and (B>>j&1)]
        inner=[C[i][j] for i,j in pairs if (A>>i&1) and (A>>j&1)]
        outside=[C[i][j] for i,j in pairs if not ((A>>i&1) and (A>>j&1))]
        V=Basis(outside); U=Basis(inner)
        k=V.rank+U.rank-Basis([*inner,*outside]).rank
        extmask=sum(((1<<W)-1)<<(W*j) for j in range(n) if B>>j&1)
        def tc(g,j): return (g>>(W*j))&((1<<W)-1)
        ell=Basis(sum(C[i][j]<<(W*j) for j in range(n) if B>>j&1)
                  for i in range(n) if A>>i&1).rank
        maxwidth=max(maxwidth,k+ell)
        D={}; allowed={}
        for (t1,s1),(a,rep1) in L.items():
            for (t2,s2),(b,rep2) in R.items():
                rows+=1
                g=(t1^t2)&extmask
                s=s1^s2
                while rep1:
                    z=rep1&-rep1
                    s ^= tc(t2,z.bit_length()-1)
                    rep1 ^= z
                rep1=L[(t1,s1)][1]
                if refine and g not in allowed:
                    allowed[g]=Basis([*ext,*(tc(g,j) for j in range(n) if B>>j&1)])
                if (allowed[g] if refine else V).reduce(s):
                    pruned+=1
                    continue
                D[g,s]=(D.get((g,s),(0,0))[0]+a*b,rep1|rep2)
        assert len(D)<=1<<(k+ell)
        return A,D
    _,D=visit(T)
    return D.get((0,0),(0,0))[0],maxwidth,rows,pruned

if __name__=="__main__":
    t=perf_counter(); rg=Random(7204)
    checked=rows=pruned=0
    for n in range(2,11):
        for _ in range(24):
            r=rg.randrange(1,7)
            C=[[0]*n for _ in range(n)]
            for i,j in combinations(range(n),2):
                C[i][j]=C[j][i]=rg.randrange(1<<r)
            A=list(range(n));rg.shuffle(A); T=tree(A,rg)
            c=sum(not syndrome(C,[i for i in range(n) if x>>i&1]) for x in range(1<<n))
            for refine in (False,True):
                d,w,j,p=count(C,T,refine)
                assert d==c
                checked+=1;rows+=j;pruned+=p
    C=[[0]*64 for _ in range(64)]
    for i in range(63): C[i][i+1]=C[i+1][i]=1<<i
    f,g=1,2
    for _ in range(1,64): f,g=g,f+g
    ans,w,*_=count(C,tree(list(range(64))))
    assert ans==g and w==2
    print(f"{checked} small comparisons, {rows} joins, {pruned} prunings; independent-edge 64-path count {ans}, width {w}; {perf_counter()-t:.3f} s")
