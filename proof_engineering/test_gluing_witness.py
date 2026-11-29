"""Exhaustive small-space differential check for certified boundary maps."""
from itertools import product
from json import dumps
from collections import Counter
from gluing_witness import maps_check
from test_meet_witness import every_space


def coords(basis):
    output = {0:0}
    for j,v in enumerate(basis):
        output.update({x ^ v: k | (1<<j) for x,k in output.items()})
    return output


def val(label, key):
    return sum((label>>i&1)*(key>>i&1) for i in range(key.bit_length())) % 2


def sum_space(a,b):
    return frozenset(x^y for x in a for y in b)


def run():
    stats = Counter()
    for n in range(4):
        spaces = every_space(n)
        for l,r,o in product(spaces,repeat=3):
            union = sum_space(l,r)
            dl = l & sum_space(r,o)
            dr = r & sum_space(l,o)
            inter = l & r
            dp = union & o
            A,B,I,D = (spaces[s] for s in (dl,dr,inter,dp))
            a,b = coords(A),coords(B)
            agree = tuple((a[v],b[v]) for v in I)
            choices = tuple(tuple((i,b[x^v]) for x,i in a.items() if x^v in b) for v in D)
            split = tuple(s[0] for s in choices)
            assert maps_check(n,A,B,I,D,agree,split)
            stats['subspace_triples'] += 1
            for u,v in product(range(1<<len(A)),range(1<<len(B))):
                ia = tuple(val(u,a[w]) for w in I)
                ib = tuple(val(v,b[w]) for w in I)
                possible = tuple({val(u,x)^val(v,y) for x,y in s} for s in choices)
                if ia==ib:
                    assert all(len(s)==1 for s in possible)
                    stats['compatible_boundary_label_pairs'] += 1
                else:
                    assert all(s=={0,1} for s in possible)
                    stats['incompatible_boundary_label_pairs'] += 1
                stats['split_value_checks'] += sum(map(len,choices))
            for j,(x,y) in enumerate(agree):
                bad = agree[:j]+((x^1,y),)+agree[j+1:]
                assert not maps_check(n,A,B,I,D,bad,split)
                stats['rejected_agreement_mutations'] += 1
            for j,(x,y) in enumerate(split):
                xs = choices[j]
                good = split[:j]+(xs[-1],)+split[j+1:]
                assert maps_check(n,A,B,I,D,agree,good)
                if good != split:
                    stats['accepted_alternative_splits'] += 1
                bad = split[:j]+((x^1,y),)+split[j+1:]
                assert not maps_check(n,A,B,I,D,agree,bad)
                stats['rejected_split_mutations'] += 1
    # Empty claimed overlap reconstructs vacuously. Must be independently
    # certified before invoking this checker; incompatible products otherwise pass.
    assert maps_check(1,(1,),(1,),(),(),(),())
    assert maps_check(1,(1,),(1,),(1,),(1,),((1,1),),((0,1),))
    assert not maps_check(1,(1,),(1,),(1,),(1,),((True,1),),((0,1),))
    assert not maps_check(1,(1,),(1,),(1,),(1,),((1,1),),((2,1),))
    stats['targeted_malformed_rejections'] = 2
    print(dumps(stats,sort_keys=True))


if __name__=='__main__':
    run()
