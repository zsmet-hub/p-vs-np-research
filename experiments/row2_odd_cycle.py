"""Minimum contradiction support for primal row weight <=2."""
from collections import deque
from random import Random
from time import perf_counter

def shortest(rows,b,n):
    adj=[[] for _ in range(n+1)]
    for i,x in enumerate(rows):
        ends=[j for j in range(n) if x>>j&1]
        a,c=(ends+[n,n])[:2]
        t=(b>>i)&1
        adj[a].append((c,t));adj[c].append((a,t))
    best=None
    for src in range(n+1):
        seen={(src,0)}; todo=deque([(src,0,0)])
        while todo:
            u,t,d=todo.popleft()
            if (u,t)==(src,1):
                best=d if best is None else min(best,d);break
            if best is not None and d>=best:continue
            for v,g in adj[u]:
                st=(v,t^g)
                if st not in seen:
                    seen.add(st);todo.append((*st,d+1))
    return best

def run():
    rng=Random(392453); start=perf_counter()
    count=0; circuits=0
    for _ in range(1000):
        n=rng.randrange(8);m=rng.randrange(12)
        rows=[sum(1<<j for j in rng.sample(range(n),rng.randrange(min(n,2)+1))) for i in range(m)]
        b=rng.randrange(1<<m)
        oracle=None
        for Y in range(1<<m):
            count+=1
            if (Y&b).bit_count()%2==0:continue
            z=0
            for i,r in enumerate(rows):
                if Y>>i&1:z^=r
            if z==0:
                v=Y.bit_count()
                oracle=v if oracle is None else min(oracle,v)
        assert oracle==shortest(rows,b,n)
        circuits+=oracle is not None
    print('cases',1000,'subsets',count,'inconsistent',circuits,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':run()
