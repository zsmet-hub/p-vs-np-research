from copy import deepcopy
from random import Random
from time import perf_counter
from affine_count_receipt import CountPlan,dot
from test_affine_unsat_receipt import topology

def main():
    rng=Random(328121);start=perf_counter()
    assignments=mutations=0;pos=neg=0
    for i in range(510):
        n=rng.randrange(8)
        A=[rng.randrange(1<<n) for _ in range(rng.randrange(7))]
        b=rng.randrange(1<<len(A))
        C=[[(rng.randrange(n),rng.randrange(2)) for _ in range(rng.randrange(1,7))]
           for _ in range(rng.randrange(7))] if n else []
        if i%67==0:C.append([])
        L=max(1,len(C)+n-len({v for c in C for v,_ in c}))
        ids=list(range(L));rng.shuffle(ids)
        P=CountPlan(n,A,b,C,topology(ids,rng))
        T=P.receipt(); want=0
        for x in range(1<<n):
            want+=all(dot(x,r)==(b>>j)&1 for j,r in enumerate(A)) and all(
                any((x>>v)&1==s for v,s in c) for c in C)
            assignments+=1
        assert P.verify_count(T,want) and not P.verify_count(T,want+1)
        mutations+=1;pos+=want>0;neg+=want==0
        q=[j for j,t in enumerate(T) if t]
        if q:
            j=rng.choice(q); fake=deepcopy(T);fake[j].pop()
            assert not P.verify_count(fake,want)
            fake=deepcopy(T);key,v=fake[j][0];fake[j][0]=(key,v+1)
            assert not P.verify_count(fake,want)
            fake=deepcopy(T);fake[j].append(fake[j][0])
            assert not P.verify_count(fake,want)
            mutations+=3
    wide=[(i,1) for i in range(128)]
    P=CountPlan(128,[],0,[wide],[0])
    assert P.verify_count([[(0,(1<<128)-1)]],(1<<128)-1)
    assert not P.verify_count([[(0,1<<128)]],1<<128)
    P=CountPlan(128,[],0,[wide,wide],[0,1,None])
    assert not P.verify_count([[],[],[]],0)
    # Intermediate D width 1, clause rank 2, exactly one row loses one extension.
    P=CountPlan(2,[],0,[[(0,1),(1,1)],[(0,1)]],[0,1,None])
    T=P.receipt();assert sorted(v for _,v in T[0])==[1,2] and P.verify_count(T,2)
    print(dict(cases=510,assignments=assignments,positive=pos,zero=neg,
          rejected_mutations=mutations,targeted_controls=4),round(perf_counter()-start,3))
if __name__=='__main__':main()
