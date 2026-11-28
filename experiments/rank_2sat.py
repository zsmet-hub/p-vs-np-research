"""Deterministic control for 2-CNF plus parity equations. No dependencies."""
import argparse
import itertools as it
import json
import random
import time


def closure(adj, seeds):
    seen = set(seeds)
    queue = list(seen)
    for i in queue:
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                queue.append(j)
    return seen


def sat2(n, clauses):
    adj = [set() for _ in range(2*n)]
    def idx(lit):
        return 2*(abs(lit)-1) + (lit < 0)
    for a,b in clauses:
        a,b = idx(a),idx(b)
        adj[a ^ 1].add(b)
        adj[b ^ 1].add(a)
    # Simpler polynomial reference SCC test via reachability, not optimal.
    for i in range(0,2*n,2):
        if i+1 in closure(adj,[i]) and i in closure(adj,[i+1]):
            return False
    return True


def reference(n, clauses):
    if not sat2(n,clauses):
        return None
    units = []
    model = 0
    for i in range(1,n+1):
        lit = i if sat2(n,clauses+units+[(i,i)]) else -i
        model |= (lit > 0) << (i-1)
        units.append((lit,lit))
    return model


def xor_form(mask, rows):
    return tuple((mask & row).bit_count() % 2 for row in rows)


def holds(mask, clauses):
    def lit(x):
        return bool(mask & (1 << (abs(x)-1))) == (x > 0)
    return all(lit(a) or lit(b) for a,b in clauses)


def solve(n, clauses, rows, rhs):
    base = reference(n,clauses)
    if base is None:
        return None
    adj = [set() for _ in range(n)]
    def ren(lit):
        pos = abs(lit)-1
        positive = (lit > 0) != bool(base & (1<<pos))
        return pos, positive
    for a,b in clauses:
        (u,p),(v,q) = ren(a),ren(b)
        assert not (p and q)  # all-zero satisfies transformed clauses
        if p != q:
            i,j = (v,u) if p else (u,v)
            adj[i].add(j)
    # Enumerating variable seeds also enumerates representatives of SCCs.
    for k in range(min(len(rows),n)+1):
        for seed in it.combinations(range(n),k):
            flip = sum(1<<i for i in closure(adj,seed))
            candidate = base ^ flip
            if holds(candidate,clauses) and xor_form(candidate,rows) == rhs:
                return candidate
    return None


def audit(n, clauses, rows):
    possible = {xor_form(a,rows) for a in range(1<<n) if holds(a,clauses)}
    for rhs in it.product((0,1),repeat=len(rows)):
        sol = solve(n,clauses,rows,rhs)
        assert (sol is not None) == (rhs in possible), (n,clauses,rows,rhs)
        if sol is not None:
            assert holds(sol,clauses) and xor_form(sol,rows) == rhs
    return 1<<len(rows)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--seed',type=int,default=20261128)
    ap.add_argument('--samples',type=int,default=300)
    a=ap.parse_args()
    start=time.monotonic()
    rng=random.Random(a.seed)
    cpool=[(i*s,j*t) for i,j in it.combinations(range(1,4),2)
           for s,t in it.product((-1,1),repeat=2)]
    count=0
    for bits in range(1<<len(cpool)):
        clauses=[c for j,c in enumerate(cpool) if bits&(1<<j)]
        for row in range(1,8):
            count+=audit(3,clauses,(row,))
    randomized=0
    for _ in range(a.samples):
        n=rng.randrange(2,8)
        literals=[i for i in range(-n,n+1) if i]
        clauses=[tuple(rng.choices(literals,k=2)) for _ in range(rng.randrange(2*n+1))]
        rows=tuple(rng.randrange(1,1<<n) for _ in range(rng.randrange(4)))
        randomized+=audit(n,clauses,rows)
    print(json.dumps(dict(seed=a.seed,random_formula_systems=a.samples,
                          exhaustive_formulas=1<<len(cpool),
                          exhaustive_formula_rhs_checks=count,
                          randomized_rhs_checks=randomized,
                          elapsed_seconds=round(time.monotonic()-start,3),
                          mismatches=0),indent=2))


if __name__=='__main__':
    main()

