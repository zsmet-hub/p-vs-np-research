"""Independent brute-force validation for the portable fixed-order counter."""
from collections import Counter
from itertools import combinations
from random import Random
import json
import subprocess
import sys
from pathlib import Path
from portable_bounded_solver import attempt, solve


def case(n, order, a, edgesets, rng):
    pairs = tuple(combinations(range(n),2))
    index = {edge:p for p,edge in enumerate(pairs)}
    rows = [sum(1 << index[tuple(sorted((order[u],order[v])))] for u,v in row)
            for row in edgesets]
    for _ in range(2*len(rows)):
        if len(rows)>1:
            i,j=rng.sample(range(len(rows)),2)
            rows[i]^=rows[j]
    rng.shuffle(rows)
    selectors=order[a:]
    counts=Counter()
    for raw in range(1<<n):
        z=sum(1<<i for i,(u,v) in enumerate(pairs) if raw>>u&1 and raw>>v&1)
        if all((z & row).bit_count()%2==0 for row in rows):
            counts[tuple(sorted(v for v in selectors if raw>>v&1))]+=1
    args=(n,order[:a],selectors,rows,len(selectors),n)
    opt=solve(*args)
    shared=solve(*args,mode='normalized')
    for result in (opt,shared):
        assert result['roots']==sum(counts.values())
        for record in result['supports']:
            assert record['roots']==counts[tuple(record['support'])]
        assert sum(x['roots'] for x in result['supports'])==result['roots']
    assert opt['rank']<=shared['rank']
    return 2 * len(opt['supports'])


def controls():
    rng=Random(20261129)
    support_tests=0
    for k in range(96):
        n=k%7+1
        a=rng.randrange(n+1)
        order=list(range(n))
        rng.shuffle(order)
        terminal=[(u,v) for u,v in combinations(range(n),2) if v>=a]
        selectors=list(combinations(range(a,n),2))
        rows=[{e for e in terminal if rng.randrange(3)==1} for _ in range(3)]
        for j in range(1,a):
            allowed=[(u,j) for u in range(j)] + [(j,v) for v in range(a,n)] + selectors
            rows.extend({e for e in allowed if rng.randrange(3)==1} for _ in range(2))
        support_tests+=case(n,order,a,rows,rng)

    pairs=tuple(combinations(range(5),2))
    def enc(*edges):
        return sum(1<<pairs.index(e) for e in edges)
    rows=[enc((0,1)),enc((1,2),(1,3),(1,4)),
          enc((0,2),(0,3)),enc((0,4),(1,3)),
          enc((2,3)),enc((2,4)),enc((3,4))]
    rows[0]^=rows[2]
    args=(5,[0,1],[2,3,4],rows,1)
    opt=attempt(*args,cap=1)
    shared=attempt(*args,cap=2,mode='normalized')
    assert opt['roots']==shared['roots']==6 and (opt['rank'],shared['rank'])==(1,2)
    rejected=attempt(*args,cap=1,mode='normalized')
    assert (rejected['status'],rejected['kind'])==('cap_exceeded','rank')
    assert 'roots' not in rejected and 'extra' not in rejected
    clique=attempt(3,[0],[1,2],[],1,3)
    assert (clique['status'],clique['kind'])==('cap_exceeded','clique') and 'roots' not in clique
    assert attempt(3,[0,1,2],[],[3],0,3)['status']=='outside_class'
    command=[sys.executable,str(Path(__file__).with_name('portable_bounded_solver.py'))]
    bad=json.loads(subprocess.check_output(command,input='{"n":3}',text=True))
    assert bad['status']=='invalid_input' and 'roots' not in bad
    return dict(scrambled_cases=96,per_support_checks=support_tests,special_count=6,
                special_ranks=[opt['rank'],shared['rank']],status_controls=4)


if __name__=='__main__':
    print(json.dumps(controls(),indent=2))
