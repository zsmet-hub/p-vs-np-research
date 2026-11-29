"""Static comb certificate checks, exact small Macaulay degrees, and path BFS."""
from cardinality_tree_degree import plus, static_degrees
from collections import deque
from time import perf_counter

def times(p,q):
    out=set()
    for a in p:
        for b in q:
            out.symmetric_difference_update([a|b])
    return out

def cert(N,ternary):
    # N layers; first layer one leaf, later layers one or two new leaves.
    X=[1<<(i if not ternary or i==0 else 2*i-1) for i in range(N)]
    Y=[0 if not ternary or i==0 else 2*X[i] for i in range(N)]
    s=[{X[0]}]
    q={}
    for i in range(1,N):
        r={X[i],Y[i]} if Y[i] else {X[i]}
        q[i]=times(s[-1],r)
        if Y[i]:
            q[i].add(X[i]|Y[i])
        s.append(s[-1]|r)
    def endpoint(a,b):
        if b==a+1:
            return {b:{X[b],Y[b]} if Y[b] else {0}}
        k=(a+b)//2
        return {**{i:times(v,plus({0},s[b])) for i,v in endpoint(a,k).items()},
                **{i:times(v,s[a]) for i,v in endpoint(k,b).items()}}
    out={i:times(v,{X[-1]}) for i,v in endpoint(0,N-2).items()} if N>2 else {}
    out[N-1]=times(s[0], plus({0},s[-2],{X[-1]}) if Y[-1] else {0})
    if N==2:  # F_00=s0(1+s0)=0.
        pass
    assert plus(*(times(q[i],r) for i,r in out.items()))=={X[0]|X[-1]}
    bound=(4 if ternary else 3)+(N-3).bit_length() if N>=3 else 4
    assert all(v.bit_count()+2<=bound for rs in out.values() for v in rs)
    return list(q.values()),X[0]|X[-1],(2*N-1 if ternary else N)

def reachable(n,k):
    Q=deque([0]); seen={0}
    while Q:
        s=Q.popleft()
        if s>>n-1&1:
            return True
        for i in range(n):
            if i and not s>>(i-1)&1:
                continue
            u=s^(1<<i)
            if u.bit_count()<=k and u not in seen:
                Q.append(u);seen.add(u)
    return False

if __name__=="__main__":
    t=perf_counter()
    small={}
    checks=0
    for ternary in [False,True]:
        for N in range(2,17):
            q,target,n=cert(N,ternary)
            checks+=1
            if n<=13:
                d=static_degrees(q,n)[1][target]
                lim=(N-3).bit_length() if N>=4 else 0
                assert d>=lim
                small[(ternary,N)]=d
    games=0
    for n in range(1,16):
        for k in range(0,6):
            assert reachable(n,k)==(n<1<<k)
            games+=1
    print(f"{checks} certificate identities, {len(small)} exact target degrees, {games} path games, {perf_counter()-t:.3f} s")
    print(small)
