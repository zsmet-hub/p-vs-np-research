"""Compare component formula to exhaustive subsystem minimization on tiny graphs."""
from random import Random
from time import perf_counter

def measure_components(n,edges,charges,fix):
    x=charges
    adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(edges):
        if i in fix:
            if fix[i]: x^=(1<<u)|(1<<v)
        else:
            adj[u].append(v);adj[v].append(u)
    rest=set(range(n));best=n+1
    while rest:
        queue=[rest.pop()]
        for v in queue:
            for u in adj[v]:
                if u in rest:rest.remove(u);queue.append(u)
        if sum((x>>v)&1 for v in queue)%2:best=min(best,len(queue))
    return best

def exhaustive(n,edges,charges,fix):
    rows=[0]*n
    for i,(u,v) in enumerate(edges):
        rows[u]|=1<<i;rows[v]|=1<<i
    available=0
    for i in range(1<<len(edges)):
        if any(((i>>j)&1)!=v for j,v in fix.items()):continue
        sat=sum(1<<v for v,row in enumerate(rows)
                if ((row&i).bit_count()&1)==((charges>>v)&1))
        available|=1<<sat
        for t in range(1<<n):
            if t&~sat==0:available|=1<<t
    return min(x.bit_count() for x in range(1<<n) if not (available>>x)&1)

def main():
    rng=Random(80213); start=perf_counter();cases=0;hist={}
    for _ in range(96):
        n=rng.randrange(2,7)
        edges=[(rng.randrange(v),v) for v in range(1,n)]
        can=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in edges]
        rng.shuffle(can);edges+=can[:rng.randrange(min(10-len(edges),len(can))+1)]
        for __ in range(8):
            charge=rng.randrange(1<<n)
            if charge.bit_count()%2==0:charge^=1
            fix={k:rng.randrange(2) for k in range(len(edges)) if rng.randrange(3)==0}
            x=measure_components(n,edges,charge,fix)
            assert x==exhaustive(n,edges,charge,fix)
            hist[x]=1+hist.get(x,0);cases+=1
    print(cases,'measures',hist,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
