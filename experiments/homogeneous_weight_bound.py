"""Sharp extra-root controls and exact weight-filtered Walsh self-reduction."""
from itertools import combinations
from random import Random
from time import perf_counter

def xor(p,q):
    return p.symmetric_difference(q)

def build_even(m):
    n=2
    qs=[]
    for _ in range(m):
        a,b=1<<n,1<<(n+1)
        qs.append({a|b,3}|{v|z for v in [a,b] for z in [1<<i for i in range(n)]})
        n+=2
    return n,qs

def build_odd(m):
    n,qs=build_even(m-2)
    a=1<<n
    return n+1, qs+[{3,a|1}, {a|(1<<i) for i in range(n)}]

def value(p,x):
    return sum(x&m==m for m in p)&1

def reduce_fixed(p, mask, val):
    out=set()
    for mon in p:
        if mon & mask & ~val == 0:
            out.symmetric_difference_update([mon & ~mask])
    return out

def ws(p,n):
    p=set(p)
    while pair:=next((t for t in p if t.bit_count()==2),0):
        x=pair&-pair
        y=pair^x
        rest={u for u in p if u&pair==0}
        l={u^x for u in p if u&pair==x}
        m={u^y for u in p if u&pair==y}
        for i in l:
            for j in m:
                rest.symmetric_difference_update([i|j])
        p=rest
        n-=2
    result=0 if p-{0} else (-1 if 0 in p else 1)*(1<<n)
    # Number of eliminated variable pairs is tracked as a multiplicative factor.
    return result,n

def count_extras(n,qs,mask=0,val=0):
    polys=[reduce_fixed(p,mask,val) for p in qs]
    remaining=n-mask.bit_count()
    combos=[set()]
    for p in polys:
        combos += [xor(p,c) for c in combos]
    total=0
    for p in combos:
        w,nleft=ws(p,remaining)
        total+=w << ((remaining-nleft)//2)
    assert total%len(combos)==0
    weight=val.bit_count()
    forced=(remaining+1 if weight==0 else 1 if weight==1 else 0)
    return total//len(combos)-forced

def get_root(n,qs):
    if not count_extras(n,qs):
        return None
    mask=val=0
    for i in range(n):
        mask|=1<<i
        if not count_extras(n,qs,mask,val):
            val|=1<<i
    return val

def extra_roots(n,qs):
    return {x for x in range(1<<n) if x.bit_count()>=2 and not any(value(p,x) for p in qs)}

if __name__=="__main__":
    t=perf_counter()
    constructions=0
    for m in range(6):
        for build in [build_even] + ([build_odd] if m>=2 else []):
            n,qs=build(m)
            assert len(qs)==m
            root=(1<<n)-1
            assert extra_roots(n,qs)=={root} and get_root(n,qs)==root
            constructions+=1
    rg=Random(41)
    checked=0
    minimal=0
    for n in range(2,9):
        mons=[a|b for a,b in combinations([1<<i for i in range(n)],2)]
        for _ in range(64):
            m=rg.randrange(5)
            qs=[{s for s in mons if rg.getrandbits(1)} for _ in range(m)]
            roots=extra_roots(n,qs)
            assert count_extras(n,qs)==len(roots)
            root=get_root(n,qs)
            assert (root in roots) if roots else root is None
            for s in roots:
                if not any(u!=s and u&s==u for u in roots):
                    w=s.bit_count()
                    assert w <= (2*m-1 if w%2 else 2*m+2)
                    minimal+=1
            checked+=1
    print(f"{constructions} extremal systems, {checked} random systems, {minimal} minimal witnesses, {perf_counter()-t:.3f} s")
