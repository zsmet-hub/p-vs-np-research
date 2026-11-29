"""Construct an optimal assignment for signed read-twice CNF."""
from collections import Counter
from random import Random

from edge_cover_rank_histograms import cyclic_rows
from quadratic_histogram_3cnf import rank


def solve(n, clauses):
    remaining = []
    for literals in clauses:
        c = set(literals)
        if not any(-j in c for j in c):
            remaining.append(c)
    occurrences = [[] for _ in range(n+1)]
    for i,c in enumerate(remaining):
        for lit in c:
            occurrences[abs(lit)].append((i,int(lit>0)))
    x = [0]*(n+1)
    covered=set()
    for j,occ in enumerate(occurrences[1:], 1):
        if len(occ)>2:
            raise ValueError("not read twice")
        signs={s for _,s in occ}
        if len(signs)==1:
            x[j]=next(iter(signs))
            covered.update(i for i,_ in occ)

    adj = {i:[] for i in range(len(remaining)) if i not in covered}
    half = {i:[] for i in adj}
    signs = {}
    for j,occ in enumerate(occurrences[1:],1):
        if len(occ)!=2 or occ[0][1]==occ[1][1]:
            continue
        live=[(i,s) for i,s in occ if i in adj]
        for i,s in live:
            signs[i,j]=s
        if len(live)==1:
            half[live[0][0]].append(j)
        elif len(live)==2:
            u,v=live[0][0], live[1][0]
            adj[u].append((v,j))
            adj[v].append((u,j))

    seen=set()
    deficiency=0
    for start in adj:
        if start in seen:
            continue
        stack=[start]
        seen.add(start)
        component=[]
        used=set()
        chord=None
        half_choice=None
        while stack:
            u=stack.pop()
            component.append(u)
            if half[u]:
                half_choice=(u,half[u][0])
            for v,j in adj[u]:
                if j in used:
                    continue
                used.add(j)
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
                else:
                    chord=(u,j)
        root, special = half_choice or chord or (start,None)
        if special is None:
            deficiency+=1
        else:
            x[special]=signs[root,special]

        reached={root}
        stack=[root]
        while stack:
            u=stack.pop()
            for v,j in adj[u]:
                if v not in reached and j!=special:
                    reached.add(v)
                    x[j]=signs[v,j]
                    stack.append(v)
        assert len(reached)==len(component)

    mask=sum(x[j]<<(j-1) for j in range(1,n+1))
    assert defect(clauses,mask)==deficiency
    return deficiency, mask


def defect(clauses, x):
    return sum(not any(bool(x & (1<<(abs(a)-1)))==(a>0) for a in c) for c in clauses)


def matrix_defect(clauses,x):
    all_lits=[tuple(c) for c in clauses]
    good=0
    incident=[]
    i=0
    for c in all_lits:
        incident.append(tuple(range(i,i+len(c))))
        for a in c:
            if bool(x & (1<<(abs(a)-1)))==(a>0):
                good|=1<<i
            i+=1
    h=sum(max(1,len(c)) for c in all_lits)
    return h-rank(cyclic_rows(incident,good))


def main():
    rng=Random(1210)
    distribution=Counter()
    for _ in range(560):
        n,m=rng.randrange(9),rng.randrange(1,8)
        clauses=[[] for _ in range(m)]
        for j in range(1,n+1):
            for _ in range(rng.randrange(3)):
                clauses[rng.randrange(m)].append(rng.choice((-1,1))*j)
        d,w=solve(n,clauses)
        assert d==min(defect(clauses,x) for x in range(1<<n))
        assert d==matrix_defect(clauses,w)
        distribution[d]+=1
    # 50 disjoint paths, each with 20 vertices and 19 conflicting bits.
    n=950
    clauses=[[] for _ in range(1000)]
    j=1
    for b in range(0,1000,20):
        for i in range(b,b+19):
            clauses[i].append(j)
            clauses[i+1].append(-j)
            j+=1
    d,w=solve(n,clauses)
    assert d==matrix_defect(clauses,w)==50
    print("560 randomized signed read-twice formulas;",dict(sorted(distribution.items())))
    print("950-variable signed forest: minimum defect 50 with checked witness")


if __name__=="__main__":
    main()

