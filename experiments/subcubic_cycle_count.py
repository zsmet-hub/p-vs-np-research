"""Finite exact controls for interpolation reducing cycle counts to subcubic graphs."""
from fractions import Fraction as F
from itertools import combinations
from json import dumps
from matching_quadratic_count import components


def split(n,E):
    copies=[[] for _ in range(n)]
    outer=[]
    for u,v in E:
        a=sum(map(len,copies)); copies[u].append(a)
        b=a+1; copies[v].append(b)
        outer.append((a,b))
    t=sum(map(len,copies))
    for C in copies:
        if not C: C.append(t); t+=1
    A=[(a,b) for C in copies for a,b in zip(C,C[1:])]
    return t,outer,A


def stretch(n,outer,A,j):
    edges=list(outer)
    for u,v in A:
        w=[u,*range(n,n+j-1),v]
        edges.extend(zip(w,w[1:]))
        n+=j-1
    return n,edges


def even_sets(n,E):
    # Construct the cycle-space via small row elimination, not subset enumeration
    # on the potentially much longer subdivided graph.
    basis={}
    for j,(u,v) in enumerate(E):
        col=(1<<u)^(1<<v)
        comb=1<<j
        while col and col.bit_length() in basis:
            x,y=basis[col.bit_length()]
            col^=x; comb^=y
        if col: basis[col.bit_length()]=col,comb
        else: yield comb


def count(n,E):
    words=[0]
    for x in even_sets(n,E):
        words += [w^x for w in words]
    return sum(3**(len(E)-w.bit_count()) for w in words)


def evaluate_one(xs,ys):
    result=F(0)
    for i,x in enumerate(xs):
        acc=ys[i]
        for j,y in enumerate(xs):
            if j!=i: acc*= (1-y)/(x-y)
        result+=acc
    return result


def control(n,G):
    old=count(n,G)
    e=len(G); k=components(n,G)
    # Independent ordinary spin sum with edge values 2/1.
    spin=sum(2**sum((x>>u&1)==(x>>v&1) for u,v in G) for x in range(1<<n))
    assert F(old)==F(spin)*F(2)**(e-n)
    N,E,A=split(n,G)
    xs,ys=[],[]
    for j in range(1,len(A)+2):
        v,H=stretch(N,E,A,j)
        assert max((sum((a==u)+(b==u) for a,b in H) for u in range(v)),default=0)<=3
        poly=F(count(v,H),3**len(H))
        xs.append(F(1,3**j))
        ys.append(poly)
    assert evaluate_one(xs,ys)*3**e==old
    return len(xs), len(H)


if __name__=='__main__':
    p=list(combinations(range(4),2))
    Gs=[(4,[e for i,e in enumerate(p) if m>>i&1]) for m in range(1<<len(p))]
    Gs += [(6,list(combinations(range(6),2))),
           (5,[(0,0),(0,1),(0,1),(0,2),(0,3),(1,3)]),
           (6,[(0,i) for i in range(1,6)])]
    stats=[control(v,g) for v,g in Gs]
    print(dumps({'graphs':len(stats),'interpolation_evaluations':sum(a for a,_ in stats),
                 'max_subcubic_edges':max(b for _,b in stats)},sort_keys=True))
