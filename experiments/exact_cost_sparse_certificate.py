"""Finite test of the exact affine cost map with degree ≤3 on both sides."""
from collections import Counter
from itertools import product
from random import Random
from time import perf_counter

def gadget(rows,n):
    pending=[]; orig=[]; N=n+1
    for row in rows:
        row=list(row)
        while len(row)>3:
            u,v,*tail=row; a=N; N+=1
            orig.append((u,v,a)); pending.append((a,u,v)); row=[a,*tail]
        if row:orig.append(tuple(row))
    complement=[]
    for a,_,_ in pending:
        d=N;N+=1
        orig.append((a,d,n)); complement.append((d,a))
    occ=Counter(i for eq in orig for i in eq)
    T=max(1,occ[n]); C=T+len(pending)
    R=max(C,max((occ[i] for i in range(n)),default=0),1)
    sizes=[R]*n+[T]+[1]*(N-n-1)
    m=0; G=[]
    for s in sizes:G.append(list(range(m,m+s)));m+=s
    idx=Counter();eq=[]
    for row in orig:
        eq.append(tuple(G[i][idx[i] if i<=n else 0] for i in row))
        idx.update(row)
    for g in G:eq.extend(zip(g,g[1:]))
    assert max(map(len,eq),default=0)<=3
    assert max(Counter(v for s in eq for v in s).values(),default=0)<=3
    return eq,G,pending,complement,R,C

def run():
    rng=Random(32011); t=perf_counter()
    st=Counter()
    for _ in range(430):
        n=rng.randrange(1,8)
        rows=[tuple(i for i in range(n+1) if rng.randrange(2)) for _ in range(rng.randrange(11))]
        eq,G,aux,comp,R,C=gadget(rows,n)
        N=len(G); M=sum(map(len,G))
        st['max_selectors']=max(st['max_selectors'],M)
        target=[]
        for z in product(range(2),repeat=n):
            x=list(z)+[1]+[0]*(N-n-1)
            for a,u,v in aux:x[a]=x[u]^x[v]
            for d,a in comp:x[d]=x[a]^1
            y=[x[i] for i,g in enumerate(G) for _ in g]
            before=all(sum(x[i] for i in row)%2==0 for row in rows)
            after=all(sum(y[i] for i in row)%2==0 for row in eq)
            assert before==after and sum(y)==R*sum(z)+C
            if before:target.append(sum(y))
            st['original_assignments']+=1
        if M<=13:
            masks=[sum(1<<j for j in e) for e in eq]
            found=[y.bit_count() for y in range(1<<M) if (y>>G[n][0])&1
                   and all((y&m).bit_count()%2==0 for m in masks)]
            assert sorted(found)==sorted(target)
            st['exhaustive_systems']+=1
            st['target_selectors_checked']+=1<<M
        st['systems']+=1
    print(dict(st),'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':run()
