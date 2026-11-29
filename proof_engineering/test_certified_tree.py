from collections import Counter
from dataclasses import replace
from functools import reduce
from json import dumps
from random import Random

from certified_tree import Node,topology,verify
from test_affine_chart import all_charts,apply
from test_meet_witness import make_cert,Frame
from compact_receipt import CountPlan,comb_tree,leaf_count
from affine_chart import _dot


def brute(n, rows, rhs, clauses):
    return sum(apply(rows,x)==rhs and all(any(x>>i&1==s for i,s in c) for c in clauses)
               for x in range(1<<n))


def produce(n,rows,rhs,clauses,tree):
    if any(not c for c in clauses):
        return None,(),[]
    actual=[x for x in range(1<<n) if apply(rows,x)==rhs]
    if not actual:
        mask=next(z for z in range(1<<len(rows)) if _dot(z,rhs)
                  and not any(_dot(apply(rows,1<<j),z)
                              for j in range(n)))
        return mask,(),[]
    chart=next(all_charts(n,rows,actual))
    q=len(chart.kernel)
    g=tuple(sum((k>>i&1)<<j for j,k in enumerate(chart.kernel)) for i in range(n))
    shapes,inside,outside=topology(n,clauses,tree,g)
    cuts=[make_cert(q,i,o) for i,o in zip(inside,outside)]
    nodes,tables,leafsets=[],[],[]
    for k,(l,r,leaf) in enumerate(shapes):
        boundary=cuts[k]
        U=boundary.common+boundary.left_only
        D=boundary.common
        def eval_labels(z,b):
            return sum(_dot(z,w)<<j for j,w in enumerate(b))
        if leaf is not None:
            leafsets.append((leaf,) if leaf<len(clauses) else ())
            extra=None
            if leaf<len(clauses):
                c=clauses[leaf]
                allowed=lambda z: any((_dot(g[i],z)^(chart.shift>>i&1))==s for i,s in c)
                z=next((z for z in range(1<<q) if not allowed(z)),None)
                if z is not None:
                    extra=(True,eval_labels(z,U))
                else:
                    target=sum((1^s^(chart.shift>>i&1))<<j for j,(i,s) in enumerate(c))
                    mask=next(z for z in range(1<<len(c)) if _dot(z,target)
                              and not reduce(
                                  int.__xor__,(g[i] for j,(i,_) in enumerate(c) if z>>j&1),0))
                    extra=(False,mask)
        else:
            leafsets.append(leafsets[l]+leafsets[r])
            a,b=cuts[l],cuts[r]
            Al,Br=a.common,b.common
            af,bf=Frame(Al),Frame(Br)
            join=make_cert(q,a.common+a.left_only,b.common+b.left_only)
            agree=tuple((af.coords(w),bf.coords(w)) for w in join.common)
            values={0:(0,0)}
            for j,v in enumerate(Al):
                values.update({w^v:(x^(1<<j),y) for w,(x,y) in values.items()})
            for j,v in enumerate(Br):
                values.update({w^v:(x,y^(1<<j)) for w,(x,y) in values.items()})
            extra=(join,agree,tuple(values[w] for w in D))
        nodes.append(Node(boundary,extra))
        counts=Counter()
        # Independent semantic table: enumerate local label restrictions of
        # satisfying global functionals, ignoring constraints outside the node.
        okay={eval_labels(z,U) for z in range(1<<q) if all(any(
                  (_dot(g[i],z)^(chart.shift>>i&1))==s for i,s in clauses[j])
                  for j in leafsets[-1])}
        for v in okay:
            counts[v & ((1<<len(D))-1)] += 1
        tables.append(sorted(counts.items()))
    return chart,tuple(nodes),tables


def run():
    rng=Random(20261129)
    stats=Counter()
    for _ in range(400):
        n,m=rng.randrange(7),rng.randrange(4)
        rows=tuple(rng.randrange(1<<n) for _ in range(m))
        rhs=rng.randrange(1<<m)
        clauses=tuple(tuple((rng.randrange(n),rng.randrange(2))
                            for _ in range(rng.randrange(4) if n else 0))
                      for _ in range(rng.randrange(5)))
        want=brute(n,rows,rhs,clauses)
        t=comb_tree(leaf_count(n,clauses))
        ids=[x for x in t if x is not None]
        rng.shuffle(ids)
        it=iter(ids)
        tree=tuple(None if x is None else next(it) for x in t)
        chart,nodes,tables=produce(n,rows,rhs,clauses,tree)
        assert verify(n,rows,rhs,clauses,tree,chart,nodes,tables,want)
        assert not verify(n,rows,rhs,clauses,tree,chart,nodes,tables,want^1)
        # Compare trusted arithmetic with original producer, not basis ordering.
        orig=CountPlan(n,rows,rhs,clauses,list(tree))
        assert orig.verify_count(orig.receipt(),want)
        stats['raw_formulas']+=1
        stats['checked_nodes']+=len(nodes)
        if nodes:
            for i,node in enumerate(nodes):
                broken=replace(node,boundary=replace(node.boundary,left_inverse_rows=(True,)))
                fake=nodes[:i]+(broken,)+nodes[i+1:]
                assert not verify(n,rows,rhs,clauses,tree,chart,fake,tables,want)
                stats['rejected_span_mutations']+=1
                if tables[i]:
                    altered=tables[:i]+[tables[i][1:]]+tables[i+1:]
                    assert not verify(n,rows,rhs,clauses,tree,chart,nodes,altered,want)
                    stats['rejected_omitted_table_cells']+=1
            stats['full_tree_formulas']+=1
        elif chart is None:
            stats['empty_clause_proofs']+=1
        else:
            stats['affine_contradiction_proofs']+=1
    # Fake empty overlap would evade pure map reconstruction; verify the
    # integrated verifier binds the meet to the actual, repeated variable.
    n,rows,rhs,clauses,tree=1,(),0,(((0,1),),((0,0),)),(0,1,None)
    chart,nodes,tables=produce(n,rows,rhs,clauses,tree)
    malformed=replace(nodes[-1],extra=(make_cert(1,(),()),(),()))
    assert verify(n,rows,rhs,clauses,tree,chart,nodes,tables,0)
    assert not verify(n,rows,rhs,clauses,tree,chart,nodes[:-1]+(malformed,),tables,0)
    stats['targeted_scope_control']=1
    print(dumps(stats,sort_keys=True))


if __name__=='__main__':
    run()
