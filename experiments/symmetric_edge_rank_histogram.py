"""Exact rank-defect histogram for 2x2 edge blocks on paths and cycles."""
from collections import Counter
from itertools import combinations
from random import Random

from quadratic_histogram_3cnf import rank


def transfer(n, edges):
    """Simple graph; edge (u,v,a,b) is violated only at bits (a,b)."""
    graph = [{} for _ in range(n)]
    for u,v,a,b in edges:
        if u == v or v in graph[u]:
            raise ValueError("simple graph required")
        graph[u][v] = a,b
        graph[v][u] = b,a
    if any(len(nb)>2 for nb in graph):
        raise ValueError("maximum degree two required")

    result = Counter({0:1})
    seen = set()
    # Endpoints first, so a path is visited from an endpoint even after relabeling.
    for start in sorted(range(n),key=lambda v:(len(graph[v]),v)):
        if start in seen:
            continue
        path = [start]
        seen.add(start)
        while (next_ := next((v for v in graph[path[-1]] if v not in seen), None)) is not None:
            path.append(next_)
            seen.add(next_)
        cycle = len(path)>2 and start in graph[path[-1]]
        local = Counter()
        for first in (0,1):
            counts = Counter({(first,0):1})
            for u,v in zip(path,path[1:]):
                next_counts = Counter()
                for (last,defect), ways in counts.items():
                    for bit in (0,1):
                        next_counts[bit,defect+((last,bit)==graph[u][v])] += ways
                counts = next_counts
            for (last,defect), ways in counts.items():
                local[defect+(cycle and (last,first)==graph[path[-1]][start])] += ways
        merged = Counter()
        for dv, a in result.items():
            for ev, b in local.items():
                merged[dv+ev] += a*b
        result = merged
    assert sum(result.values())==1<<n
    return result


def checked_defect(edges, x):
    rs = []
    for j,(u,v,a,b) in enumerate(edges):
        aa,bb = ((x>>u)&1)==a, ((x>>v)&1)==b
        rs.extend(((2|aa)<<(2*j),(1|2*bb)<<(2*j)))
    return 2*len(edges)-rank(rs)


def main():
    rng = Random(1120)
    cases, assignments = 0,0
    for n in range(6):
        all_edges = list(combinations(range(n),2))
        for g in range(1<<len(all_edges)):
            graph = [(u,v) for i,(u,v) in enumerate(all_edges) if g>>i&1]
            if any(sum(i in e for e in graph)>2 for i in range(n)):
                continue
            edges = [(u,v,rng.randrange(2),rng.randrange(2)) for u,v in graph]
            want = Counter(checked_defect(edges,x) for x in range(1<<n))
            assert transfer(n,edges)==want
            cases+=1
            assignments+=1<<n
    n=257
    path = [(i,i+1,1,1) for i in range(n-1)]
    f=[0,1]
    for _ in range(n+2):
        f.append(f[-1]+f[-2])
    p,c = transfer(n,path),transfer(n,path+[(n-1,0,1,1)])
    assert p[0]==f[n+2] and c[0]==f[n-1]+f[n+1]
    assert p[n-1]==c[n]==1
    print(cases,"signed graphs;",assignments,"exterior assignments; 257-bit path and cycle passed")


if __name__=="__main__":
    main()

