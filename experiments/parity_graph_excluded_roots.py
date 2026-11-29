"""Boolean Chevalley parity graph with explicit known odd root set."""
from itertools import product
from random import Random
import json

DUMMY = -1  # A constant monomial is 0, not the dummy.


def rows_at(rows, x):
    return [(DUMMY,) + tuple(s for s in row if s & x == s) for row in rows]


def graph(n, rows, known):
    assert sum(max((s.bit_count() for s in row), default=0)
               for row in rows) < n
    assert len(known) % 2 and len(set(known)) == len(known)
    assert all(all(len(e) % 2 == 1 for e in rows_at(rows, x)) for x in known)
    paired = {}
    for i in range(1, len(known), 2):
        u,v = known[i:i+2]
        paired[u],paired[v]=v,u

    def neighbors(vertex):
        x, chosen, side = vertex
        if not (0 <= x < 1 << n and side in (0,1) and len(chosen)==len(rows)):
            return ()
        enabled = rows_at(rows, x)
        if not all(z in row for z,row in zip(chosen, enabled)):
            return ()
        twin = (x,chosen,1-side)
        if side:
            used = 0
            for z in chosen:
                if z != DUMMY:
                    used |= z
            free = ((1 << n)-1) ^ used
            assert free
            return twin, (x ^ (free & -free),chosen,side)
        for i,(z,row) in enumerate(zip(chosen,enabled)):
            start = len(row) % 2
            j = row.index(z)
            if j >= start:
                partner = row[start+((j-start)^1)]
                return twin, (x,chosen[:i]+(partner,)+chosen[i+1:],side)
        if x in paired:
            return twin, (paired[x],chosen,side)
        return (twin,)

    return neighbors


def check(n, rows, known):
    roots = {x for x in range(1 << n)
             if all(len(e) % 2 == 1 for e in rows_at(rows,x))}
    neighbors = graph(n,rows,known)
    assert neighbors((1 << n,(DUMMY,)*len(rows),0)) == ()
    leaves, vertices = set(), 0
    for x in range(1 << n):
        for chosen in product(*rows_at(rows,x)):
            for side in (0,1):
                v = x,chosen,side
                links = neighbors(v)
                assert v not in links and len(set(links))==len(links)
                assert all(v in neighbors(w) for w in links)
                if len(links)==1:
                    assert side==0 and chosen==(DUMMY,)*len(rows)
                    leaves.add(x)
                vertices += 1
    assert leaves == (roots - set(known[1:]))
    start = (known[0],(DUMMY,)*len(rows),0)
    current, prev = start, None
    for distance in range(vertices+1):
        ahead = [x for x in neighbors(current) if x!=prev]
        if not ahead:
            assert current[0] in roots-set(known)
            return vertices, distance
        prev,current=current,ahead[0]
    raise AssertionError('seed path did not terminate')


if __name__ == "__main__":
    rng = Random(90750)
    # Include the constant monomial, a zero row, and a degree-three control.
    cases = [(3,[(),(0,1)],(1,3,5)), (5,[(0,7)],(7,15,23))]
    for n in range(2,7):
        for _ in range(12):
            left = n-1
            rows = []
            for i in range(3):
                d = rng.randrange(left+1)
                left -= d
                rows.append(tuple(s for s in range(1 << n)
                                  if s.bit_count() <= d and rng.getrandbits(1)))
            roots = tuple(x for x in range(1 << n)
                          if all(len(r)%2 for r in rows_at(rows,x)))
            if roots:
                cases.append((n,rows,roots[:min(5,len(roots)-1)]))
    evidence = [check(*case) for case in cases]
    print(json.dumps(dict(cases=len(evidence), vertices=sum(x[0] for x in evidence),
                          longest_seed_walk=max(x[1] for x in evidence)),indent=2))
