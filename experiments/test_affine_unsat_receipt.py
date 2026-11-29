from itertools import product
from random import Random
from time import perf_counter
from affine_unsat_receipt import Plan,dot

def topology(ids,rng):
    if len(ids)==1:return ids
    p=rng.randrange(1,len(ids))
    return topology(ids[:p],rng)+topology(ids[p:],rng)+[None]

def run():
    rng=Random(195019)
    stats=dict(cases=0,assignments=0,accepted_unsat=0,sat_rejected=0,malformed_or_unsound_rejected=0)
    start=perf_counter()
    for i in range(640):
        n=rng.randrange(8)
        rows=[rng.randrange(1<<n) for _ in range(rng.randrange(7))]
        rhs=rng.randrange(1<<len(rows))
        clauses=[[(rng.randrange(n),rng.randrange(2)) for _ in range(rng.randrange(1,7))]
                 for _ in range(rng.randrange(7))] if n else []
        if i%53==0:clauses.append([])
        L=max(1,len(clauses)+n-len({v for C in clauses for v,_ in C}))
        ids=list(range(L));rng.shuffle(ids)
        tr=topology(ids,rng)
        plan=Plan(n,rows,rhs,clauses,tr)
        sat=False
        for x in range(1<<n):
            good=all(dot(x,r)==(rhs>>j)&1 for j,r in enumerate(rows))
            good &= all(any((x>>v)&1==s for v,s in C) for C in clauses)
            sat |= good
            stats['assignments']+=1
        exact=[sorted(s) for s in plan.exact()]
        assert plan.verify(exact) != sat
        if sat:
            stats['sat_rejected']+=1
            exact[-1]=[]
            assert not plan.verify(exact)
            stats['malformed_or_unsound_rejected']+=1
        else:stats['accepted_unsat']+=1
        stats['cases']+=1
    # Two opposite units. Swapping a feasible leaf row for the forbidden
    # row keeps list cardinality but must not pass. Also reject duplicates.
    p=Plan(1,[],0,[[(0,1)],[(0,0)]],[0,1,None])
    assert p.verify([[1],[0],[]])
    assert not p.verify([[0],[0],[]])
    assert not p.verify([[1,1],[0],[]])
    assert not p.verify([[0,1],[0],[]]) # padded row forces nonempty root
    # Rank-large leaf, width zero: unused affine coordinate families
    # do not require an exponential leaf projection.
    big=[(i,1) for i in range(128)]
    p=Plan(128,[],0,[big],[0])
    assert len(p.nodes[0][0])==128 and p.rules[0][0]==0 and p.exact()==[{0}]
    # Large width adversarial omitted leaf rows: verifier must not expand them.
    p=Plan(128,[],0,[big,big],[0,1,None])
    assert max(d for d,_,_ in p.rules)==128 and not p.verify([[],[],[]])
    # Affine-consistent formula with fixed coordinate violating one clause.
    assert Plan(1,[1],0,[[(0,1)]],[0]).verify([[]])
    # Empty formula with all explicit variables unconstrained is SAT.
    assert not Plan(0,[],0,[],[0]).verify([[]])
    # Missing/duplicated leaf rejected even when both leaves have equal span.
    try:Plan(1,[],0,[[(0,1)],[(0,0)]],[0,0,None])
    except ValueError:pass
    else:raise AssertionError("duplicate leaf accepted")
    print(stats,'targeted_controls',8,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':run()
