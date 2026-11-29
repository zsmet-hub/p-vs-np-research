"""Deterministic finite RUP tests for a resolution-transparent MQ lift."""
from itertools import combinations, product
from random import Random
from time import perf_counter

def rup(cnf, clause):
    active = set(-x for x in clause)
    while True:
        old = len(active)
        for C in cnf:
            if any(x in active for x in C):
                continue
            r = [x for x in C if -x not in active]
            if not r:
                return True
            if len(r) == 1:
                active.add(r[0])
        if old == len(active):
            return False

def guards(n):
    N = 2*n + 2
    a,b = N-1,N
    g = []
    for p in range(1,N,2):
        q = p+1
        g += [C for w in range(1,N+1) if w not in (p,q)
              for C in [(-w,-p,q),(-w,p,-q)]]
        if p != a:
            g += [(-p,-q,a),(-p,q,-a)]
    selector = {}
    j = N
    for x,y in combinations(range(1,N+1),2):
        j += 1
        selector[j] = (x,y)
        g += [(-j,x),(-j,y)]
    level = list(selector)
    tree = {}
    while len(level) > 1:
        nex = []
        for i in range(0,len(level)-1,2):
            j += 1
            tree[j] = (level[i],level[i+1])
            g.append((-j,*tree[j]))
            nex.append(j)
        if len(level)%2:
            nex += [level[-1]]
        level = nex
    root, = level
    g.append((root,))
    return g, selector, tree, root

def truth_table(f, support):
    return [tuple(-v if v in ones else v for v in support)
            for bits in product((0,1), repeat=len(support))
            if sum(set(m) <= (ones := {v for v,z in zip(support,bits) if z})
                   for m in f)%2]

def check(n):
    N = 2*n+2
    a,b = N-1,N
    g,s,t,root = guards(n)
    control = g[:]
    lines = 0
    for v in (a,b):
        for j in [*s,*t]:
            C = (-j,v)
            assert rup(control,C)
            control.append(C)
            lines += 1
        assert rup(control,(v,))
        control.append((v,))
        lines += 1
    vals = {a,b}
    vals.update(j for j, pair in s.items() if pair==(a,b))
    unpaired = set(range(1,a))
    for j,(l,r) in t.items():
        if l in vals or r in vals:
            vals.add(j)
    assert root in vals
    for C in g:
        # Constant assignment of all nondata symbols, then identify each data pair.
        if any(abs(x) not in unpaired and ((x>0)==(abs(x) in vals)) for x in C):
            continue
        left = {((abs(x)+1)//2)*(1 if x>0 else -1) for x in C if abs(x) in unpaired}
        assert any(-x in left for x in left)
    r = Random(7611+n)
    mons = [()] + [(i,) for i in range(1,n+1)] + list(combinations(range(1,n+1),2))
    for _ in range(10):
        f = [m for m in mons if r.getrandbits(1)]
        def hom(m):
            return (a,b) if not m else ((a,2*m[0]-1) if len(m)==1 else tuple(2*x-1 for x in m))
        source = sorted({v for m in f for v in m})
        # Always explicitly include both anchors in target truth-table support.
        h = truth_table([hom(m) for m in f], [*(2*x-1 for x in source),a,b])
        projected = {tuple((abs(x)+1)//2*(1 if x>0 else -1) for x in C if abs(x)<a)
                     for C in h if all(x not in (a,b) for x in C)}
        assert projected == set(truth_table(f,source))
    # A local negative control: one selector does not assert arbitrary data bits.
    if n:
        only_ab = next(j for j,pair in s.items() if pair==(a,b))
        assert not rup(g,(-only_ab,1))
    return lines,len(s)

if __name__ == '__main__':
    ts = perf_counter()
    res = [check(n) for n in range(13)]
    print(f"{sum(x for x,_ in res)} RUP lines; "
          f"{sum(y for _,y in res)} selectors; 130 CNF projections; "
          f"{perf_counter()-ts:.3f} s")
