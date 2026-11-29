"""Exact finite tests of the quadratic norm and affine-hyperplane restriction."""
from collections import Counter
from json import dumps


def rem(x, p):
    while x.bit_length() >= p.bit_length():
        x ^= p << (x.bit_length()-p.bit_length())
    return x


def find_irreducible(n):
    for p in range((1<<n)|1,1<<(n+1),2):
        if all(rem(p,d) for k in range(1,n//2+1)
               for d in range(1<<k,1<<(k+1))):
            return p
    raise AssertionError('finite field polynomial not found')


def mul(a,b,p):
    v=0
    while b:
        if b&1: v^=a
        a <<= 1
        b >>= 1
    return rem(v,p)


def power(x,k,p):
    v=1
    while k:
        if k&1: v=mul(v,x,p)
        k>>=1
        x=mul(x,x,p)
    return v


def rank(rows):
    basis={}
    for v in rows:
        while v:
            z=v.bit_length()-1
            if z not in basis:
                basis[z]=v
                break
            v^=basis[z]
    return len(basis)


def check(m):
    q=1<<m
    n=2*m
    p=find_irreducible(n)
    N=[power(x,q+1,p) for x in range(1<<n)]
    sub=[x for x in range(1<<n) if power(x,q,p)==x]
    assert len(sub)==q
    full=Counter(N)
    short=Counter(N[(1<<(n-1)):])
    assert set(full)==set(sub) and full[0]==1 and all(full[x]==q+1 for x in sub if x)
    assert set(short)==set(sub)-{0} and min(short.values())>=2
    negative=0
    for a in sub[1:]:
        def component(x):
            v=mul(a,N[x],p)
            acc=0
            for _ in range(m):
                acc^=v
                v=mul(v,v,p)
            assert acc in (0,1)
            return acc
        M=tuple(sum((component((1<<i)^(1<<j))^component(1<<i)^component(1<<j))<<j
                    for j in range(n)) for i in range(n))
        assert rank(M)==n
        assert rank([v & ((1<<(n-1))-1) for v in M[:-1]])==n-2
        assert sum((-1)**component(x) for x in range(1<<n))==-q
        bias=sum((-1)**component(x) for x in range(1<<(n-1),1<<n))
        assert bias in (-q,0)
        negative+=bias==-q
    assert negative==q//2
    return dict(m=m, field_modulus=hex(p), full_domain=1<<n, affine_half=1<<(n-1),
                checked_components=q-1,negative_slice_coefficients=negative,full_rank=n,slice_rank=n-2,
                missing_outputs=sorted(set(sub)-set(short)))


if __name__=='__main__':
    print(dumps([check(m) for m in range(1,7)],sort_keys=True))
