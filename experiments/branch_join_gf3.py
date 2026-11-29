"""Exact Fourier/matrix join over GF(3), with a small-instance oracle."""
from dataclasses import dataclass
from itertools import product
from random import Random
from time import perf_counter
from branch_join_strassen import blocks

@dataclass(frozen=True)
class R:
    a:int
    b:int=0
    def __add__(self,y):
        y=y if isinstance(y,R) else R(y)
        return R(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,y):
        return R(self.a-y.a,self.b-y.b)
    def __mul__(self,y):
        y=y if isinstance(y,R) else R(y)
        return R(self.a*y.a-self.b*y.b,self.a*y.b+self.b*y.a-self.b*y.b)
    __rmul__=__mul__

W=(R(1),R(0,1),R(-1,-1))
def ft(xs,d,sgn):
    h=1
    for _ in range(d):
        for i in range(0,len(xs),3*h):
            for j in range(i,i+h):
                old=[xs[j+k*h] for k in range(3)]
                for a in range(3):
                    xs[j+a*h]=sum((old[k]*W[(sgn*a*k)%3] for k in range(3)),R(0))
        h*=3
    return xs

def trial(n,generators,rng,stats):
    zero=(0,)*n
    def add(x,y,s=1):return tuple((a+s*b)%3 for a,b in zip(x,y))
    def span(xs,init=()):
        b=list(init); v=[zero]
        def extend(x):return [add(y,x,s) for s in range(3) for y in v]
        for x in b:v=extend(x)
        for x in sorted(xs):
            if x not in v:v=extend(x);b.append(x)
        return b,v
    def dual(x,m):return [(x//3**i)%3 for i in range(m)]
    def value(x,co,m):return sum(a*b for a,b in zip(dual(x,m),dual(co,m)))%3
    U,V,O=(set(span(x)[1]) for x in generators)
    D1=U & {add(v,o) for v in V for o in O}
    D2=V & {add(u,o) for u in U for o in O}
    D=O & {add(u,v) for u in U for v in V}
    I=U&V; J=I&D
    jb=span(J)[0]; ib=span(I,jb)[0]
    ab=span(D&D1,jb)[0][len(jb):]; bb=span(D&D2,jb)[0][len(jb):]
    cb=span(D,jb+ab+bb)[0][len(jb+ab+bb):]
    def split(x):
        u=next(u for u in sorted(U) if add(x,u,-1) in V)
        return u,add(x,u,-1)
    lift=[split(x) for x in cb]
    b1,v1=span(D1,ib+ab+[p[0] for p in lift])
    b2,v2=span(D2,ib+bb+[p[1] for p in lift])
    assert set(v1)==D1 and set(v2)==D2 and len(v1)==len(D1) and len(v2)==len(D2)
    a,b,c,t,j=map(len,(ab,bb,cb,ib,jb))
    A=[rng.randrange(-2,7) for _ in v1]; B=[rng.randrange(-2,7) for _ in v2]
    at=[ft([R(A[z+(3**t)*x]) for x in range(3**(len(b1)-t))],len(b1)-t,1) for z in range(3**t)]
    bt=[ft([R(B[z+(3**t)*x]) for x in range(3**(len(b2)-t))],len(b2)-t,1) for z in range(3**t)]
    result=[0]*len(D)
    for eta in range(3**j):
        zs=range(eta,3**t,3**j); freq=[R(0)]*(3**(a+b+c))
        # Strassen implementation tiles powers of two. Pad each small rectangle
        # to power-of-two dimensions for this correctness-only control.
        pad=lambda n:1<<(n-1).bit_length()
        for g in range(3**c):
            M=[[at[z][u+g*3**a] for z in zs] for u in range(3**a)]
            N=[[bt[z][v+g*3**b] for v in range(3**b)] for z in zs]
            szs=tuple(map(pad,(len(M),len(N),len(N[0]))))
            def pads(rows,x,y):
                return [r+[R(0)]*(y-len(r)) for r in rows]+[[R(0)]*y for _ in range(x-len(rows))]
            out=blocks(pads(M,*szs[:2]),pads(N,*szs[1:]),min(szs).bit_length()-1,stats)
            for u,v in product(range(3**a),range(3**b)):
                freq[u+(v+g*3**b)*3**a]=out[u][v]
        for p,w in enumerate(ft(freq,a+b+c,-1)):
            assert w.b==0 and w.a%len(freq)==0
            result[eta+3**j*p]=w.a//len(freq)

    id1={v:i for i,v in enumerate(v1)}; id2={v:i for i,v in enumerate(v2)}
    sp=[split(x) for x in jb+ab+bb+cb]; oracle=[0]*len(D)
    for f,u in enumerate(A):
        for g,v in enumerate(B):
            if f%3**t!=g%3**t:continue
            z=sum(((value(f,id1[x],len(b1))+value(g,id2[y],len(b2)))%3)*3**h for h,(x,y) in enumerate(sp))
            oracle[z]+=u*v
    assert result==oracle
    stats['cases']+=1;stats['rows']+=len(D)

def main():
    rng=Random(125103);start=perf_counter()
    stats=dict(strassen_internal=0,cases=0,rows=0)
    for _ in range(300):
        n=rng.randrange(1,6)
        trial(n,[[tuple(rng.randrange(3) for _ in range(n)) for _ in range(rng.randrange(n+1))] for _ in range(3)],rng,stats)
    e=[[int(i==j) for i in range(5)] for j in range(5)]
    trial(5,[[tuple(e[i]) for i in (0,2,3)],[tuple(e[i]) for i in (1,2,4)],
              [tuple(e[i]) for i in (0,1)]+[tuple(a+b for a,b in zip(e[3],e[4]))]],rng,stats)
    print(stats,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
