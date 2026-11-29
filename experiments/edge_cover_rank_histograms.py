"""Rank-defect histograms from edge subsets: exact cycle-block and tree checks."""
from collections import Counter
from itertools import combinations
from quadratic_histogram_3cnf import rank


def cyclic_rows(incident, chosen):
    offset = 0
    for edges in incident:
        d = max(1, len(edges))
        for j in range(d):
            row = 1 << j
            if not edges or not chosen & (1 << edges[j]):
                row ^= 1 << ((j+1) % d)
            yield row << offset
        offset += d


def incidences(n, edges):
    return [tuple(i for i,e in enumerate(edges) if v in e) for v in range(n)]


def uncovered_distribution(n, edges):
    incident = incidences(n, edges)
    masks = [sum(1 << i for i in e) for e in incident]
    width = sum(max(1,len(e)) for e in incident)
    counts = Counter()
    for x in range(1<<len(edges)):
        v = sum(not (x & mask) for mask in masks)
        assert width-rank(cyclic_rows(incident,x)) == v
        counts[v]+=1
    return counts


def convolve(left, right):
    out=Counter()
    for i,a in left.items():
        for j,b in right.items():
            out[i+j]+=a*b
    return out


def forest_distribution(n, edges):
    neighbors=[[] for _ in range(n)]
    for u,v in edges:
        neighbors[u].append(v)
        neighbors[v].append(u)
    parent={}
    order=[]
    roots=[]
    for v in range(n):
        if v in parent:
            continue
        parent[v]=None
        roots.append(v)
        stack=[v]
        while stack:
            u=stack.pop()
            order.append(u)
            for w in neighbors[u]:
                if w==parent[u]:
                    continue
                if w in parent:
                    raise ValueError("forest required")
                parent[w]=u
                stack.append(w)

    F={}
    for u in reversed(order):
        used=[Counter({0:1}),Counter()]
        for w in neighbors[u]:
            if parent.get(w)!=u:
                continue
            new=[Counter(),Counter()]
            for before in (0,1):
                for bit in (0,1):
                    new[before|bit].update(convolve(used[before],F[w][bit]))
            used=new
        F[u]=[used[1]+Counter({v+1:a for v,a in used[0].items()}),
              used[0]+used[1]]
    ans=Counter({0:1})
    for r in roots:
        ans=convolve(ans,F[r][0])
    assert sum(ans.values())==1<<len(edges)
    return ans


def main():
    cases, forests, assigns=0,0,0
    for n in range(6):
        all_edges=list(combinations(range(n),2))
        for mask in range(1<<len(all_edges)):
            edges=[edge for i,edge in enumerate(all_edges) if mask>>i&1]
            expected=uncovered_distribution(n, edges)
            try:
                actual=forest_distribution(n,edges)
            except ValueError:
                pass
            else:
                assert actual==expected
                forests+=1
            cases+=1
            assigns+=1<<len(edges)

    star=[(0,i) for i in range(1,257)]
    ways=forest_distribution(257,star)
    from math import comb
    assert ways==Counter({d:comb(256,d) for d in range(256)}|{257:1})
    print(cases,"rank-tested graphs;",forests,"forests;",assigns,"edge subsets")
    print("257-vertex star verified as a 512-center-bit forest case")


if __name__=="__main__":
    main()

