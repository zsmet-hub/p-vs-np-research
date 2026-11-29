"""In-memory prototype: check count receipts without the elimination Plan."""
from dataclasses import dataclass
from types import SimpleNamespace

from affine_chart import _dot, _word, verify_chart
from gluing_witness import maps_check
from meet_witness import lincomb, verify_meet
from sorted_count_check import verify_tables


@dataclass(frozen=True)
class Node:
    boundary: object
    extra: object


def topology(n, clauses, tree, generators):
    used = {i for c in clauses for i,_ in c}
    factors = list(clauses)+[(i,) for i in range(n) if i not in used]
    if not factors:
        factors = [()]
    if type(tree) is not tuple or len(tree) != 2*len(factors)-1:
        raise ValueError('node inventory')
    gs = [tuple(generators[i] for i,_ in c) for c in clauses]
    gs += [(generators[i],) for i in range(n) if i not in used]
    if not gs:
        gs = [()]
    stack,seen,shapes,inside = [],set(),[],[]
    for t in tree:
        if t is None:
            if len(stack)<2:
                raise ValueError('arity')
            r,l = stack.pop(),stack.pop()
            shapes.append((l,r,None))
            inside.append(tuple(sorted(set(inside[l]+inside[r]))))
        else:
            if type(t) is not int or not 0<=t<len(gs) or t in seen:
                raise ValueError('leaf inventory')
            seen.add(t)
            shapes.append((None,None,t))
            inside.append(tuple(sorted(set(gs[t]))))
        stack.append(len(inside)-1)
    if len(stack)!=1 or len(seen)!=len(gs):
        raise ValueError('inventory')
    outside = [() for _ in inside]
    for k,(l,r,_) in reversed(tuple(enumerate(shapes))):
        if l is not None:
            outside[l] = tuple(sorted(set(outside[k]+inside[r])))
            outside[r] = tuple(sorted(set(outside[k]+inside[l])))
    return shapes,inside,outside


def verify(n, rows, rhs, clauses, tree, chart, nodes, tables, expected):
    if (type(n) is not int or n<0 or type(rows) is not tuple
            or not _word(rhs,len(rows)) or any(not _word(v,n) for v in rows)
            or not _word(expected,n+1) or expected>1<<n or type(clauses) is not tuple
            or any(type(c) is not tuple or any(type(z) is not tuple or len(z)!=2
                   or type(z[0]) is not int or not 0<=z[0]<n or type(z[1]) is not int
                   or z[1] not in (0,1) for z in c) for c in clauses)):
        return False
    if chart is None:
        return expected==0 and any(not c for c in clauses) and nodes==() and tables==[]
    if type(chart) is int:
        return (expected==0 and nodes==() and tables==[] and _word(chart,len(rows))
                and _dot(chart,rhs)==1 and lincomb(chart,rows)==0)
    if any(not c for c in clauses) or not verify_chart(n,rows,rhs,chart):
        return False
    q = len(chart.kernel)
    g = tuple(sum(((v>>i)&1)<<j for j,v in enumerate(chart.kernel)) for i in range(n))
    try:
        shapes,inside,outside = topology(n,clauses,tree,g)
    except ValueError:
        return False
    if type(nodes) is not tuple or len(nodes)!=len(shapes):
        return False
    for k,node in enumerate(nodes):
        if type(node) is not Node or not verify_meet(q,inside[k],outside[k],node.boundary):
            return False
    plan = SimpleNamespace(n=n,trivial=False, nodes=[],rules=[],leaf_counts={})
    # No optional shortcuts for nonempty trees: every scope was bound above.
    for k,(l,r,leaf) in enumerate(shapes):
        cert = nodes[k].boundary
        U = cert.common + cert.left_only
        D = cert.common
        d = len(D)
        plan.nodes.append([U])
        extra = nodes[k].extra
        if l is None:
            forbid = None
            if leaf < len(clauses):
                c = clauses[leaf]
                h = cert.left_inverse_rows[:len(U)]
                forms = tuple(sum(_dot(w,g[i])<<j for j,w in enumerate(h)) for i,_ in c)
                b = sum((1^s^((chart.shift>>i)&1))<<j for j,(i,s) in enumerate(c))
                if type(extra) is not tuple or len(extra)!=2 or type(extra[0]) is not bool:
                    return False
                consistent,value = extra
                if consistent:
                    if not _word(value,len(U)) or any(
                            _dot(f,value)!=((b>>j)&1) for j,f in enumerate(forms)):
                        return False
                    forbid = value & ((1<<d)-1)
                elif not _word(value,len(forms)) or lincomb(value,forms) or not _dot(value,b):
                    return False
            elif extra is not None:
                return False
            plan.leaf_counts[k]=(1<<(len(U)-d),forbid)
            plan.rules.append((d,None,False))
        else:
            if type(extra) is not tuple or len(extra)!=3:
                return False
            join,agree,split = extra
            left,right=nodes[l].boundary,nodes[r].boundary
            if not verify_meet(q,left.common+left.left_only,right.common+right.left_only,join):
                return False
            if not maps_check(q,left.common,right.common,join.common,D,agree,split):
                return False
            plan.rules.append((d,(l,r,agree,split),True))
    return verify_tables(plan,tables,expected)
