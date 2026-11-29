"""Exact sparse-overlap exclusion at a finite-field leaf; oracle for small ranks."""
from collections import Counter
from itertools import product
from random import Random
from time import perf_counter

def rank_count(rows,n,q):
    piv={}
    for col,rhs in rows:
        v=[x%q for x in col]+[rhs%q]
        for j in sorted(piv):
            c=v[j]
            if c:v=[(a-c*b)%q for a,b in zip(v,piv[j])]
        j=next((j for j in range(n) if v[j]),None)
        if j is None:
            if v[-1]:return 0
        else:
            inv=pow(v[j],-1,q)
            piv[j]=[(x*inv)%q for x in v]
    return q**(n-len(piv))

def prepare(fibers,n,q):
    fs=[f for f in fibers if rank_count(f,n,q)>0]
    m=len(fs)
    adj=[{j for j in range(m) if i!=j and rank_count(fs[i]+fs[j],n,q)>0} for i in range(m)]
    active=set(range(m)); delta=0; groups=[]
    while active:
        i=min(active,key=lambda j:(len(adj[j]&active),j))
        later=sorted(adj[i]&active);delta=max(delta,len(later));active.remove(i)
        def cliques(chosen,options):
            groups.append(chosen)
            for p,j in enumerate(options):
                cliques(chosen+[j],[k for k in options[p+1:] if k in adj[j]])
        cliques([i],later)
    return fs,delta,groups

def exact(fs,groups,boundary,n,q):
    out=rank_count(boundary,n,q)
    for nodes in groups:
        s=rank_count(boundary+[r for i in nodes for r in fs[i]],n,q)
        out+=(-1 if len(nodes)%2 else 1)*s
    return out

def main():
    rng=Random(36904); start=perf_counter()
    stats=Counter()
    for _ in range(180):
        q=rng.choice((2,3,5));n=rng.randrange(1,5)
        row=lambda:(tuple(rng.randrange(q) for _ in range(n)),rng.randrange(q))
        fibers=[[row() for _ in range(rng.randrange(1,n+2))] for _ in range(rng.randrange(9))]
        B=[row()[0] for _ in range(rng.randrange(min(n,3)+1))]
        fs,d,groups=prepare(fibers,n,q)
        dot=lambda v,x:sum(a*b for a,b in zip(v,x))%q
        oracle=Counter()
        for x in product(range(q),repeat=n):
            stats['assignments']+=1
            if not any(all(dot(v,x)==r for v,r in f) for f in fibers):
                oracle[tuple(dot(v,x) for v in B)]+=1
        for beta in product(range(q),repeat=len(B)):
            assert exact(fs,groups,list(zip(B,beta)),n,q)==oracle[beta]
            stats['rows']+=1
        stats['cliques']+=len(groups);stats['max_degeneracy']=max(stats['max_degeneracy'],d)
    # Pairwise nonempty but jointly inconsistent; triple must contribute 0.
    f=[[((1,0),0)],[((0,1),0)],[((1,1),1)]]
    fs,d,g=prepare(f,2,2)
    assert len(g)==7 and d==2 and exact(fs,g,[],2,2)==1
    # Wide disjoint fibers: a rank-80 leaf with 24 exact five-bit prefixes.
    n=80
    e=[tuple(int(j==i) for j in range(n)) for i in range(5)]
    f=[[(v,(u>>j)&1) for j,v in enumerate(e)] for u in range(24)]
    fs,d,g=prepare(f,n,2)
    assert d==0 and len(g)==24 and exact(fs,g,[],n,2)==8*2**75
    print(dict(stats),'random_cases',180,'analytic_controls',2,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
