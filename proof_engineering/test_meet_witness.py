"""Independently enumerate tiny subspaces and test proposed meet certificates."""
import itertools as it
import json
import pathlib
import random
import sys
from collections import Counter
from dataclasses import replace

from meet_witness import Meet, verify_meet

sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'experiments'))
from affine_unsat_receipt import Frame, meet


def span(basis):
    s = {0}
    for v in basis:
        s |= {x ^ v for x in s}
    return s


def every_space(n):
    # All spaces by closure under adding an independent vector rather than
    # trusting elimination or enumerating only compiler outputs.
    seen = {frozenset({0}): ()}
    queue = [frozenset({0})]
    for s in queue:
        for v in range(1 << n):
            if v not in s:
                z = s | frozenset(x ^ v for x in s)
                if z not in seen:
                    seen[z] = seen[s] + (v,)
                    queue.append(z)
    return seen


def make_cert(n, l, r):
    # Use the existing elimination compiler as an untrusted producer.
    i = tuple(meet(Frame(l),Frame(r)).b)
    bl, br = Frame(i+l), Frame(i+r)
    x, y = tuple(bl.b[len(i):]), tuple(br.b[len(i):])
    d = i+x+y
    # Solve d^T h_j = e_j using the producer, not the checker.
    equations = Frame(d + tuple(1 << k for k in range(n)))
    square = tuple(equations.b)
    s = Frame(sum(((v >> k) & 1) << j for j, v in enumerate(square))
              for k in range(n))
    h = tuple(s.coords(1 << j) for j in range(len(d)))
    fl, fr = Frame(l), Frame(r)
    def representation(g, f):
        # Coefficient order must refer to original lists even if redundant.
        positions = [g.index(v) for v in f.b]
        return lambda v: sum(1 << k for j, k in enumerate(positions)
                             if (f.coords(v) >> j) & 1)
    il, ir = representation(l,fl), representation(r,fr)
    return Meet(i,x,y,tuple(bl.coords(v) for v in l),tuple(il(v) for v in i+x),
                tuple(br.coords(v) for v in r),tuple(ir(v) for v in i+y),h)


def require(x, tag):
    if not x:
        raise AssertionError(tag)


def run():
    count = Counter()
    rng = random.Random(20261129)
    for n in range(5):
        spaces = every_space(n)
        require(len(spaces) == (1,2,5,16,67)[n], ('number of spaces', n))
        for (a, l), (b, r) in it.product(spaces.items(),repeat=2):
            c = make_cert(n,l,r)
            require(verify_meet(n,l,r,c), ('valid certificate', n,l,r,c))
            require(span(c.common) == a & b, ('meet', n,l,r,c))
            require(1 << len(c.common) == len(a & b), ('basis',n,l,r,c))
            count['subspace_pairs'] += 1
            if (len(l)+len(r)) and rng.randrange(5) == 0:
                ll = l+(0,)+(l[:1] if l else ())
                rr = r+(0,)+(r[:1] if r else ())
                ww = make_cert(n,ll,rr)
                require(verify_meet(n,ll,rr,ww), ('redundant', n,ll,rr,ww))
                require(span(ww.common) == a & b, ('redundant meet', n,ll,rr,ww))
                count['redundant_inputs'] += 1
            for f in ('common','left_only','right_only','left_inverse_rows'):
                old = getattr(c,f)
                if old:
                    k = rng.randrange(len(old))
                    bad = replace(c,**{f:old[:k]+(old[k]^(1<<rng.randrange(n)),)+old[k+1:]})
                    if verify_meet(n,l,r,bad):
                        # Changes in a complementary coordinate or inverse
                        # outside the direct sum may still be valid.
                        require(span(bad.common) == a & b, ('forged meet',n,l,r,bad))
                        count['retained_valid_mutations'] += 1
                    else:
                        count['rejected_mutations'] += 1
    # Dropping the direct-sum identity would permit a fake empty intersection.
    bad = Meet((),(1,),(1,),(1,),(1,),(1,),(1,),(1,1))
    require(not verify_meet(2,(1,),(1,),bad),'fake empty meet with both inclusions')
    n,l,r = 3,(1,2),(1,4)
    c = make_cert(n,l,r)
    malformed = [replace(c,common=(True,)),replace(c,right_only=(16,)),
                 replace(c,left_from_chart=(1,)),replace(c,chart_from_left=(-1,2)),
                 replace(c,right_from_chart=(1,4)),replace(c,chart_from_right=(1,0)),
                 replace(c,left_inverse_rows=(1,2)), None]
    for bad in malformed:
        require(not verify_meet(n,l,r,bad), ('malformed',bad))
    count['targeted_rejections'] = len(malformed)+1
    print(json.dumps(count,sort_keys=True))


if __name__ == '__main__':
    run()
