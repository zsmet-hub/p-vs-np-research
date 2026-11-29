"""Subset DP for exact small-case OBDD-layer width and linear rank-width."""
from itertools import combinations, permutations
from random import Random

from quadratic_continuation_count import cut


def costs(n, terms):
    out = []
    for sub in range(1 << n):
        order = sorted(range(n), key=lambda j:not ((sub>>j)&1))
        sizes = [1 << order.index(j) for j in range(n)]
        a = sub.bit_count()
        rewritten = [sum(sizes[j] for j in range(n) if m>>j&1) for m in terms]
        rho, _, _, width, _, _ = cut(a, n-a, rewritten)
        out.append((rho,width))
    return out


def minimum(cost, component):
    best = [cost[0][component]]
    choice = [None]
    for sub in range(1,len(cost)):
        pairs = [(best[sub ^ (1<<j)],j) for j in range(sub.bit_length()) if sub>>j&1]
        curr, last = min(pairs)
        best.append(max(curr,cost[sub][component]))
        choice.append(last)
    sub=len(cost)-1
    order=[]
    while sub:
        j=choice[sub]
        order.append(j)
        sub ^= 1<<j
    return best[-1],tuple(reversed(order))


def score(cost, order, component):
    sub=0
    best=cost[0][component]
    for j in order:
        sub |= 1<<j
        best=max(best,cost[sub][component])
    return best


def audit(n, q):
    c=costs(n,q)
    r,ro=minimum(c,0)
    w,wo=minimum(c,1)
    other=[(score(c,o,0),score(c,o,1),o) for o in permutations(range(n))]
    assert r==min(row[0] for row in other)
    assert w==min(row[1] for row in other)
    assert score(c,wo,1)==w and score(c,ro,0)==r
    assert (1<<r)<=w<=score(c,ro,1)<=(2<<r)
    tie=next((row for row in other if row[0]==r and row[1]>w),None)
    return r,w,tie


if __name__=="__main__":
    rng=Random(1250)
    total=0
    control=None
    for n in range(6):
        edges=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
        for g in range(1<<len(edges)):
            q=[m for i,m in enumerate(edges) if g>>i&1]
            q.extend(1<<i for i in range(n) if rng.randrange(2))
            q += [0] if rng.randrange(2) else []
            r,w,tie=audit(n,q)
            if tie and control is None:
                control=(n,q,r,w,tie)
            total+=1
    assert audit(2,[3])[:2]==(1,2)
    assert audit(4,[3,5,9,6,10,12])[:2]==(1,4)
    assert control is not None
    print(total,"graphs with seeded affine parts")
    print("minimum-rank layout need not minimize exact width:",control)

