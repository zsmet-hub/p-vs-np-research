"""Succinct degree-two parity graph for guaranteed extra homogeneous roots."""
from homogeneous_weight_bound import build_even
from itertools import combinations,product
from random import Random
from time import perf_counter

class ParityGraph:
    def __init__(self,n,qs):
        assert n%2==0 and n>2*len(qs)
        self.n=n
        self.qs=tuple(tuple(sorted(q)) for q in qs)

    def enabled(self,x):
        return [(0,)+tuple(s for s in q if x&s==s) for q in self.qs]

    def matching(self,x,ts,side):
        if side==1:
            U=0
            for mon in ts:
                U|=mon
            free=((1<<self.n)-1)^U
            assert free
            return (x^(free&-free),ts,side)
        for i,(row,z) in enumerate(zip(self.enabled(x),ts)):
            skip=len(row)&1
            j=row.index(z)
            if j>=skip:
                return (x,ts[:i]+(row[((j-skip)^1)+skip],)+ts[i+1:],side)
        if x.bit_count()==1:
            bit=x.bit_length()-1
            return (1<<(bit^1),ts,side)
        return None

    def neighbors(self,v):
        x,ts,side=v
        if not (0<=x<1<<self.n and side in [0,1] and len(ts)==len(self.qs)
                and all(z in row for z,row in zip(ts,self.enabled(x)))):
            return ()
        twin=(x,ts,side^1)
        mv=self.matching(*v)
        return (twin,) if mv is None else (twin,mv)

    def walk(self,budget):
        s=(0,(0,)*len(self.qs),0)
        prev=None
        curr=s
        for t in range(budget+1):
            ahead=[u for u in self.neighbors(curr) if u!=prev]
            if not ahead:
                assert curr!=s and curr[0].bit_count()>=2
                assert all(sum(e!=0 for e in row)%2==0 for row in self.enabled(curr[0]))
                return t,curr[0]
            prev,curr=curr,ahead[0]
        return None

    def exhaustive(self):
        count=ends=0
        for x in range(1<<self.n):
            rows=self.enabled(x)
            root=all(len(row)%2==1 for row in rows)
            for ts in product(*rows):
                for side in (0,1):
                    v=(x,ts,side)
                    nb=self.neighbors(v)
                    assert all(v in self.neighbors(w) for w in nb)
                    assert len(set(nb))==len(nb) and v not in nb
                    expected=side==0 and root and not any(ts) and x.bit_count()!=1
                    assert (len(nb)==1)==expected
                    ends+=expected
                    count+=1
        assert ends>=2 and ends%2==0
        assert self.walk(count)
        assert not self.neighbors((0,(-1,)*len(self.qs),3))
        return count,ends

if __name__=="__main__":
    t=perf_counter()
    rg=Random(59)
    vc=ec=0
    cases=0
    for m in range(4):
        n=2*m+2
        mons=[a|b for a,b in combinations([1<<i for i in range(n)],2)]
        for _ in range(8 if m<3 else 4):
            qs=[{s for s in mons if rg.getrandbits(1)} for _ in range(m)]
            v,e=ParityGraph(n,qs).exhaustive()
            vc+=v
            ec+=e
            cases+=1
    lens=[]
    for m in range(9):
        n,qs=build_even(m)
        w=ParityGraph(n,qs).walk(100000)
        assert w is None or w[1]==(1<<n)-1
        lens.append(None if w is None else w[0])
    print(f"{cases} systems, {vc} validated vertices, {ec} odd vertices, {perf_counter()-t:.3f} s")
    print(f"Extremal m=0..8 paths (None if >100000): {lens}")
