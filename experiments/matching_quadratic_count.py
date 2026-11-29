"""Tiny differential check of matching-supported MQ ↔ binary cut-code weight."""
from itertools import combinations
from json import dumps


def components(n,E):
    parent=list(range(n))
    def r(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    for a,b in E:
        parent[r(a)]=r(b)
    return len({r(a) for a in range(n)})


def check(n,edges):
    m=len(edges)
    k=components(n,edges)
    # Cut space and all its linear checks, intentionally exponential tiny oracle.
    code={sum(((t>>a^t>>b)&1)<<i for i,(a,b) in enumerate(edges))
          for t in range(1<<n)}
    assertions=[u for u in range(1<<m) if all(not ((u&v).bit_count()&1) for v in code)]
    exact=0
    for x in range(1<<(2*m)):
        p=sum(((x>>(2*j)&1)*(x>>(2*j+1)&1))<<j for j in range(m))
        exact+=all(not ((p&a).bit_count()&1) for a in assertions)
    enumerator=sum(3**(m-v.bit_count()) for v in code)
    # At (2,3), x-1=1 and y-1=2, yielding a subgraph sum.
    tutte=sum(2**(u.bit_count()-n+components(n,[e for j,e in enumerate(edges) if u>>j&1]))
              for u in range(1<<m))
    assert exact==enumerator==(1<<(n-k))*tutte
    assert len(code)==1<<(n-k)
    return exact,1<<(2*m)


if __name__=='__main__':
    pairs=list(combinations(range(4),2))
    cases=[tuple(e for i,e in enumerate(pairs) if j>>i&1) for j in range(1<<len(pairs))]
    cases+=[((0,1),(0,1),(1,2),(2,2)),((0,0),),()]
    vals=[check(4,e) for e in cases]
    print(dumps(dict(graph_cases=len(cases),raw_assignments=sum(n for _,n in vals),
                     parallel_loop_case_count=vals[-3][0]),sort_keys=True))
