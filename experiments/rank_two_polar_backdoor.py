"""Detect an affine slicing backdoor for GF(2) systems with rank-two polar rows."""
from itertools import combinations
from random import Random
from json import dumps
from collections import Counter


def coords(v,basis):
    word=0
    for j,(u,i) in sorted(basis.items(),reverse=True):
        if v>>j&1:
            v^=u
            word^=i
    return None if v else word


def insert(v,basis,index):
    word=1<<index
    while v:
        j=v.bit_length()-1
        if j not in basis:
            basis[j]=v,word
            return True
        u,i=basis[j]
        v^=u
        word^=i
    return False


def rowspace(edges,n):
    rows=[0]*n
    for i,j in edges:
        rows[i]^=1<<j
        rows[j]^=1<<i
    basis={}
    independent=[]
    for v in rows:
        if insert(v,basis,len(independent)):
            independent.append(v)
    return independent


def find_gate(n,planes,k):
    """None means the rank-2 input has no linear-form gate of dimension <= k."""
    def walk(gate,basis):
        for plane in planes:
            if not any(coords(v,basis) is not None for v in plane):
                if len(gate)==k:
                    return None
                for v in plane:
                    ext=basis.copy()
                    assert insert(v,ext,len(gate))
                    out=walk(gate+(v,),ext)
                    if out is not None:
                        return out
                return None
        return gate
    return walk((),{})


def dot(a,b):
    return (a&b).bit_count()&1


def affine_count(n, rows):
    basis={}
    for l,c in rows:
        w=l | (c<<n)
        while w:
            j=(w&((1<<n)-1)).bit_length()-1
            if j<0:
                return 0
            if j not in basis:
                basis[j]=w
                break
            w^=basis[j]
    return 1<<(n-len(basis))


def solve(n, equations, k):
    """Each equation is (distinct edge tuple, linear bitmask, constant)."""
    polys=[]
    for es,l,c in equations:
        p=rowspace(es,n)
        if len(p) not in (0,2):
            raise ValueError('rank promise fails')
        if p:
            a,b=p
            polys.append(((a,b,a^b),l,c))
        else:
            polys.append(((),l,c))
    gate=find_gate(n,[p for p,_,_ in polys if p],k)
    if gate is None:
        return None
    basis={}
    for i,v in enumerate(gate):
        assert insert(v,basis,i)
    defs=[]
    for p,l,c in polys:
        if not p:
            defs.append((0,0,l,c))
            continue
        a=next(v for v in p if coords(v,basis) is not None)
        b=next(v for v in p if v!=a)
        defs.append((coords(a,basis),b,l^(a&b),c))
    return gate,sum(affine_count(n,[(v,z>>j&1) for j,v in enumerate(gate)]+
                                  [(l^(b if dot(a,z) else 0),c) for a,b,l,c in defs])
                    for z in range(1<<len(gate)))


def verify():
    def span(bs):
        s={0}
        for v in bs:
            s|={v^u for u in s}
        return frozenset(s)
    def spaces(n):
        ss={frozenset({0})}
        for k in range(n):
            ss |= {s|frozenset(v^x for x in s) for s in ss for v in range(1<<n)}
        return sorted(ss,key=len)
    def qedges(a,b,n):
        return tuple((i,j) for i,j in combinations(range(n),2)
                     if (a>>i&1)*(b>>j&1)^(a>>j&1)*(b>>i&1))
    def exact(n,eqs):
        return sum(all((sum((x>>i&1)*(x>>j&1) for i,j in es)+dot(x,l)+c)%2==0
                       for es,l,c in eqs) for x in range(1<<n))
    rng=Random(20261129)
    stats=Counter()
    for n in (3,4,5):
        ss=spaces(n)
        planes=[tuple(sorted(s-{0})) for s in ss if len(s)==4]
        sets = ([tuple(p for j,p in enumerate(planes) if mask>>j&1)
                 for mask in range(1<<len(planes))] if n==3
                else [tuple(rng.sample(planes,rng.randrange(10))) for _ in range(220)])
        for ps in sets:
            best=next(len(s).bit_length()-1 for s in ss if all(s.intersection(p) for p in ps))
            eqs=[(qedges(a,b,n),rng.randrange(1<<n),rng.randrange(2)) for a,b,_ in ps]
            eqs.append(((),rng.randrange(1<<n),rng.randrange(2)))
            if best:
                assert solve(n,eqs,best-1) is None
            got,count=solve(n,eqs,best)
            assert len(got)==best and all(span(got).intersection(p) for p in ps)
            assert count==exact(n,eqs)
            stats['tiny_exact_count_and_minimum_gate']+=1
        if n==5:
            edges=tuple(combinations(range(n),2))
            for mask in range(1<<len(edges)):
                occupied=tuple(e for j,e in enumerate(edges) if mask>>j&1)
                ps=tuple((1<<a,1<<b,(1<<a)|(1<<b)) for a,b in occupied)
                best=next(len(s).bit_length()-1 for s in ss if all(s.intersection(p) for p in ps))
                cv=min(v.bit_count() for v in range(1<<n)
                       if all(v&((1<<a)|(1<<b)) for a,b in occupied))
                assert best==cv
                stats['vertex_cover_controls']+=1
    n=96
    star=[(((0,i),),0,0) for i in range(1,n)]
    assert solve(n,star,1)==((1,), (1<<(n-1))+1)
    # Triangle ANF contains a diagonal correction after refactoring; use
    # non-coordinate gates in the exhaustive comparisons above.
    tri=[(((0,1),(0,2),(1,2)),0,0)]
    assert solve(3,tri,1)[1]==4
    try:
        solve(4,[(((0,1),(2,3)),0,0)],4)
    except ValueError:
        stats['rank4_rejections']+=1
    else:
        raise AssertionError('wrong rank promise')
    # Rank-two inputs with a single reference plane that meets both other
    # planes, despite a rank-four element in their linear span.
    ref=[(((0,1),),0,0),(((0,2),),0,0),(((1,3),),0,0)]
    assert len(rowspace(((0,2),(1,3)),4))==4
    assert solve(4,ref,2)[1]==exact(4,ref)
    stats['explicit_controls']=3
    print(dumps(stats,sort_keys=True))

if __name__=='__main__':
    verify()
