"""Exact tests for the quotient-dimension common singular extension criterion."""
from itertools import combinations, product
from random import Random
import json


def span(words):
    out = {0}
    for w in words:
        out |= {x ^ w for x in out}
    return out


def evaluate(rows, x):
    return sum((sum(x & s == s for s in row) % 2) << i
               for i, row in enumerate(rows))


def squares_to_boolean_basis(rows, columns):
    values = [evaluate(rows,x) for x in columns]
    assert not any(values)
    out = [set() for _ in rows]
    for i,j in combinations(range(len(columns)),2):
        v = evaluate(rows,columns[i]^columns[j])
        for k,row in enumerate(out):
            if v >> k & 1:
                row.add((1 << i) | (1 << j))
    return out


def extensions(rows,n,U):
    common = span(U)
    assert all(evaluate(rows,u)==0 for u in common)
    W = {x for x in range(1<<n)
         if all(evaluate(rows,x^u)==evaluate(rows,x) for u in U)}
    st = len(W).bit_length()-1
    assert len(W)==1 << st and common<=W
    return st, {x for x in W-common if not evaluate(rows,x)}


def sharp(m,t):
    n = (m+1)*t + 2*m
    cols = [1<<i for i in range(n)]
    rows = []
    for i in range(m):
        p=1<<((m+1)*t+2*i)
        q=p<<1
        Y=t*(i+1)
        rows.append({(1<<j)|(1<<(Y+j)) for j in range(t)} | {p,q,p|q})
        for a in ((m+1)*t+2*i,(m+1)*t+2*i+1):
            cols[a]^=1 | (1<<Y)
    normal=squares_to_boolean_basis(rows,cols)
    assert len(span(cols))==1<<n
    for b in range(1<<n):
        original=0
        for i,c in enumerate(cols):
            if b>>i&1:
                original ^= c
        assert evaluate(normal,b)==evaluate(rows,original)
    dim,extra=extensions(normal,n,[1<<i for i in range(t)])
    assert dim-t==2*m and not extra
    wider_dim,wider=extensions(normal,n+1,[1<<i for i in range(t)])
    assert wider_dim-t==2*m+1 and (1<<n) in wider
    return 1<<n


if __name__ == '__main__':
    rng=Random(90820)
    controls = 0
    sharp_instances = [(m,t) for m,t in product(range(1,3),range(1,3))]
    lifts = sum(sharp(m,t) for m,t in sharp_instances)
    for n,t,m in product(range(4,10),range(1,3),range(1,4)):
        U=[1<<i for i in range(t)]
        allowed = [(1<<i)|(1<<j) for i,j in combinations(range(n),2) if j>=t]
        for _ in range(12):
            rows=[{s for s in allowed if rng.getrandbits(1)} for _ in range(m)]
            d,extra=extensions(rows,n,U)
            if d-t>2*m:
                assert extra
                controls+=1
    print(json.dumps(dict(sharp_instances=len(sharp_instances),coordinate_checks=lifts,
                          random_instances=432,strict_bound_eligible=controls),indent=2))
