"""Exact minimum weight contradiction with a graphic backbone."""
from random import Random
from time import perf_counter

def min_certificate(n,cols,b):
    parent=list(range(n+1))
    def root(x):
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    def union(x,y):
        parent[root(x)]=root(y)
    exceptions=[]
    for x in cols:
        bits=[i for i in range(n) if x>>i&1]
        if len(bits)==1:union(bits[0],n)
        if len(bits)==2:union(*bits)
        if len(bits)>2:exceptions.append(x)
    comp={}
    for i in range(n):
        u=root(i)
        if u!=root(n):comp[u]=comp.get(u,0)|(1<<i)
    # Store only reached syndromes: count bounded by rank of compressed map.
    dp={0:0}
    for x in comp.values():
        s=sum(((x&y).bit_count()&1)<<i for i,y in enumerate([b]+exceptions))
        nd=dict(dp)
        for a,w in dp.items():nd[a^s]=min(nd.get(a^s,n+1),w+x.bit_count())
        dp=nd
    return dp.get(1),len(dp)

def main():
    rng=Random(643275);start=perf_counter();checks=0;solvable=0;peak=0
    for _ in range(1200):
        n=rng.randrange(1,13); b=rng.randrange(1<<n)
        cols=[]
        for k in range(rng.randrange(18)):
            if rng.randrange(5):
                s=rng.sample(range(n),rng.randrange(min(n,2)+1))
                cols.append(sum(1<<x for x in s))
            else:cols.append(rng.randrange(1<<n))
        want=None
        for y in range(1<<n):
            checks+=1
            if (y&b).bit_count()%2 and all((y&x).bit_count()%2==0 for x in cols):
                want=min(want if want is not None else n+1,y.bit_count())
        got,states=min_certificate(n,cols,b)
        assert want==got
        peak=max(peak,states);solvable+=got is not None
    print('cases',1200,'candidates',checks,'inconsistent_cases',solvable,
          'peak_states',peak,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
