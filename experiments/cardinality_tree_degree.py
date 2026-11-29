"""PC3 construction and exact static formal-degree Macaulay controls over GF(2)."""
from collections import Counter
from itertools import combinations, product
from random import Random
from time import perf_counter

def tree(leaves, rng=None):
    queue=[((i,),[]) for i in leaves]
    while len(queue)>1:
        if rng:
            rng.shuffle(queue)
        k = min(3,len(queue))
        if rng and len(queue)>3 and rng.randrange(2):
            k=2
        kids,queue = queue[:k],queue[k:]
        group=tuple(i for l,_ in kids for i in l)
        queue.append((group,kids))
    return queue[0]

def plus(*rows):
    p=set()
    for q in rows:
        p.symmetric_difference_update(q)
    return p

def mul(a,b):
    out=set()
    for p,q in product(a,b):
        if p.bit_count()+q.bit_count() > 3:
            raise ValueError("Formal degree cap")
        out.symmetric_difference_update([p|q])
    return out

def make(T):
    known=set()
    eqs=[]
    def visit(node):
        leaves,kids=node
        if not kids:
            return
        for child in kids:
            visit(child)
        pars=[set(x) for x,_ in kids]
        Q=plus(*(mul(A,B) for A,B in combinations(pars,2)))
        eqs.append(Q)
        for A,B in combinations(pars,2):
            AB=Q if len(pars)==2 else mul(plus({0},A,B),Q)
            assert AB==mul(A,B)
            for x in A:
                left={x|z for z in A if z!=x}
                assert left<=known and left==plus(mul({x},A),{x})
                xB=plus(mul({x},AB),mul(left,B))
                assert xB==mul({x},B)
                for y in B:
                    right={y|z for z in B if z!=y}
                    assert right<=known and right==plus(mul({y},B),{y})
                    xy=plus(mul({y},xB),mul({x},right))
                    assert xy=={x|y}
                    known.update(xy)
    visit(T)
    assert known=={a|b for a,b in combinations(T[0],2)}
    return eqs

def insert(p,basis):
    while p:
        i=p.bit_length()
        if i not in basis:
            basis[i]=p
            return True
        p ^= basis[i]
    return False

def static_degrees(qs,n):
    remaining={a|b for a,b in combinations([1<<i for i in range(n)],2)}
    out=Counter()
    by_pair={}
    basis={}
    for d in range(2,n+3):
        for I in combinations([1<<i for i in range(n)],d-2):
            m=sum(I)
            for q in qs:
                p=0
                for t in q:
                    p ^= 1 << (m|t)
                insert(p,basis)
        for t in tuple(remaining):
            p=1<<t
            while p and p.bit_length() in basis:
                p ^= basis[p.bit_length()]
            if not p:
                remaining.remove(t)
                by_pair[t]=d
                out[d]+=1
        if not remaining:
            return out,by_pair
    raise AssertionError("Missing exact certificate")

if __name__=="__main__":
    start=perf_counter()
    rng=Random(876)
    summary=Counter()
    trees=0
    best=(-1,None,None)
    for n in range(2,12):
        for j in range(12):
            src=tree([1<<i for i in range(n)],None if j==0 else rng)
            qs=make(src)
            hist,deg=static_degrees(qs,n)
            summary.update(hist)
            trees+=1
            for t,d in deg.items():
                if d>best[0]:
                    best=(d,t,qs)
    print(f"{trees} trees, {sum(summary.values())} targets, degrees {dict(sorted(summary.items()))}, {perf_counter()-start:.3f} s")
    print("Maximum observed d, monomial mask, equations:",best)
