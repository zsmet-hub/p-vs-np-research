"""Finite validation of a bounded-degree minimum affine certificate reduction."""
from collections import Counter
from itertools import product
from random import Random
from time import perf_counter

def reduce_problem(rows,n,K):
    # rows are lists of nonzero coefficient positions of [H | s]; t is n.
    aux=[]; eq=[]
    for row in rows:
        now=list(row)
        while len(now)>3:
            u,v,*tail=now
            a=n+1+len(aux)
            aux.append((a,u,v));eq.append((u,v,a));now=[a,*tail]
        if now:eq.append(tuple(now))
    counts=Counter(x for e in eq for x in e if x<=n)
    B=len(aux)
    R=max(B+1,max((counts[i] for i in range(n)),default=0))
    T=max(1,counts[n])
    sizes=[R]*n+[T]+[1]*B
    groups=[]; pos=0
    for sz in sizes:
        groups.append(list(range(pos,pos+sz)));pos+=sz
    idx=Counter(); out=[]
    for e in eq:
        target=[]
        for x in e:
            j=idx[x] if x<=n else 0
            target.append(groups[x][j]);idx[x]+=1
        out.append(tuple(target))
    for group in groups:
        out.extend(zip(group,group[1:]))
    weights=Counter(x for e in out for x in e)
    assert max(map(len,out),default=0)<=3 and max(weights.values(),default=0)<=3
    return out,groups,aux,R*K+B+T

def verify(rows,n,K,stats):
    eq,g,aux,limit=reduce_problem(rows,n,K)
    rep=g[n][0]
    src=[]; dst=[]
    for z in product((0,1), repeat=n):
        x=list(z)+[1]+[0]*len(aux)
        for i,u,v in aux:x[i]=x[u]^x[v]
        y=[x[i] for i,grp in enumerate(g) for _ in grp]
        sat=all(sum(x[i] for i in r)%2==0 for r in rows)
        valid=bool(y[rep]) and all(sum(y[i] for i in r)%2==0 for r in eq)
        assert valid==sat
        if sat:src.append(sum(z));dst.append(sum(y))
        stats['projected_assignments']+=1
    assert (min(src,default=K+1)<=K)==(min(dst,default=limit+1)<=limit)
    variables=sum(map(len,g))
    if variables<=13:
        masks=[sum(1<<i for i in r) for r in eq]
        f=[y.bit_count() for y in range(1<<variables)
           if (y>>rep)&1 and all((y&m).bit_count()%2==0 for m in masks)]
        assert sorted(f)==sorted(dst)
        stats['full_enumerations']+=1
        stats['full_assignments']+=1<<variables
    stats['cases']+=1
    stats['auxiliary_cases']+=bool(aux)
    stats['max_variables']=max(stats['max_variables'],variables)

def main():
    rng=Random(8876);stats=Counter();start=perf_counter()
    for _ in range(480):
        n=rng.randrange(1,9)
        rows=[tuple(i for i in range(n+1) if rng.randrange(2)) for j in range(rng.randrange(11))]
        verify(rows,n,rng.randrange(n+1),stats)
    # No long rows but a variable occurs 30 times: copy count must be
    # chosen independently of the auxiliary count.
    verify([(0,1)]*30,1,1,stats)
    print(dict(stats),'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
