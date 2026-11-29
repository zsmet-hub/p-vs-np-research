"""Exercise the actual mixed-affine branch DP on polynomial-width fixed points."""
from random import Random
from time import perf_counter
from affine_count_receipt import CountPlan

def fixture(parents):
    n=len(parents); children=[[] for _ in parents]; roots=[]
    clauses=[[(2*i,0),(2*i+1,0)] for i in range(n)]
    row=[];b=0
    for v,p in enumerate(parents):
        if p is None:
            roots.append(v)
            continue
        cl=len(clauses); aux=2*cl
        children[p].append((v,cl))
        clauses.append([(aux,0),(aux+1,0)])
        for bit in (0,1):
            row.append((1<<(aux+bit))|(1<<(2*v+bit))|(1<<(2*p+bit)))
            b=(b<<1)|1
    def emit(v):
        yield v
        for w,e in children[v]:
            yield from emit(w)
            yield e; yield None; yield None
    T=[]
    for v in roots:
        prior=bool(T)
        T+=list(emit(v))
        if prior:T.append(None)
    return CountPlan(2*len(clauses),row,b,clauses,T if T else [0]),len(roots)

def main():
    rng=Random(495002);cases=width2=nodes=0;t=perf_counter()
    data=[[None],[None,0],[None]+list(range(71)),[None]+[0]*71,[None]*72]
    for n in (5,8,13,21,34):
        for _ in range(12):
            data.append([None]+[None if rng.randrange(4)==0 else rng.randrange(v) for v in range(1,n)])
    for f in data:
        P,h=fixture(f)
        width=max(d for d,_,_ in P.rules)
        assert width==(2 if h<len(f) else 0)
        cnt=3**h*2**(len(f)-h)
        cert=P.receipt()
        assert P.verify_count(cert,cnt)
        nodes+=len(P.rules);width2+=width==2;cases+=1
    print('cases',cases,'width_two',width2,'DP_nodes',nodes,'max_vertices',
          max(map(len,data)),'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':main()
