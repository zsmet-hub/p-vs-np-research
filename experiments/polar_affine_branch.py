"""Joint mixed SAT counting by one common polar quotient plus RHS branches."""
from random import Random
from time import perf_counter
from affine_count_receipt import CountPlan
from affine_unsat_receipt import Frame,image_kernel,unpack,dot,meet
from quadratic_iterative_reduction import radical,eval_f
from test_affine_unsat_receipt import topology

def branch(n,m,c,L,H):
    R=radical(n,m,H);F=Frame(R);W=[]
    for j in range(n):
        dep,_=F.put(1<<j)
        if not dep:W.append(1<<j)
    s=len(W);d=len(R)
    f=[eval_f(c,L,H,r)^c for r in R]
    T=len(Frame(f))
    # Form coordinates in the requested R-then-W basis, independently of
    # any echelon order chosen to build W.
    C=Frame(R+W)
    def packed(e):
        a=C.coords(e)
        return (a>>d)|(unpack(a&((1<<d)-1),f)<<s)
    columns=[packed(1<<i) for i in range(n)]
    normals=[sum(((z>>j)&1)<<i for i,z in enumerate(columns)) for j in range(s+m)]
    outputs=[w|(eval_f(c,L,H,unpack(w,W))<<s) for w in range(1<<s)]
    assert len(Frame(normals))==s+T
    return normals,outputs,s,T

def main():
    rng=Random(415033);t=perf_counter(); assignments=branches=consistent=cuts=0
    for _ in range(300):
        n=rng.randrange(1,7);m=rng.randrange(5)
        c=rng.randrange(1<<m);L=[rng.randrange(1<<m) for i in range(n)]
        H=[(i,j,rng.randrange(1<<m)) for i in range(n) for j in range(i+1,n) if rng.randrange(3)==0]
        C=[[(rng.randrange(n),rng.randrange(2)) for _ in range(rng.randrange(1,5))]
           for _ in range(rng.randrange(6))]
        leaves=max(1,len(C)+n-len({v for a in C for v,_ in a}))
        tr=topology(list(range(leaves)),rng)
        P=CountPlan(n,[],0,C,tr); k=max(d for d,_,_ in P.rules)
        normals,targets,s,rank=branch(n,m,c,L,H);N=Frame(normals)
        counts=0; shape=None
        outside={len(P.nodes)-1:Frame()}; predicted={}
        for i in reversed(range(len(P.nodes))):
            U,l,r,_=P.nodes[i];V=outside.pop(i)
            d=P.rules[i][0];predicted[i]=d+len(N)-len(meet(U,N))-len(meet(V,N))
            if l is not None:
                outside[l]=Frame(V.b+P.nodes[r][0].b);outside[r]=Frame(V.b+P.nodes[l][0].b)
            cuts+=1
        for rhs in targets:
            A=CountPlan(n,normals,rhs,C,tr);branches+=1
            if A.trivial:continue
            consistent+=1;dims=tuple(d for d,_,_ in A.rules)
            if shape is not None:assert dims==shape
            shape=dims
            assert max(dims)<=k+s+rank
            assert all(d==predicted[j] for j,d in enumerate(dims))
            receipt=A.receipt();sub=dict(receipt[-1]).get(0,0)
            assert A.verify_count(receipt,sub)
            counts+=sub
        expected=0
        for x in range(1<<n):
            assignments+=1
            expected+=eval_f(c,L,H,x)==0 and all(any(((x>>v)&1)==a for v,a in clause) for clause in C)
        assert counts==expected
    # Tight width change for the fixed cut x|y with t diagonal constraints.
    k=12;U=Frame(1<<i for i in range(k));V=Frame(1<<(k+i) for i in range(k))
    N=Frame((1<<i)^(1<<(k+i)) for i in range(k))
    assert len(meet(U,V))==len(meet(U,N))==len(meet(V,N))==0 and len(N)==k
    print(dict(cases=300,assignments=assignments,branches=branches,consistent=consistent,
               cut_formulas=cuts,sharp_fixed_cut=k),round(perf_counter()-t,3))
if __name__=='__main__':main()
