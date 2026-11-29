"""Tiny checks for affine flats in the image of high-polar-rank maps."""
from collections import Counter
from itertools import combinations,product
from json import dumps
from quadratic_norm_fibers import find_irreducible,power


def parity(v): return v.bit_count()&1


def small():
    images=Counter()
    best=None
    # Independent quadratic coordinate coefficients on all pair monomials;
    # enumerate every linear perturbation. Output shifts preserve deficiency.
    for L in product(range(8),repeat=3):
        img=set()
        for x in range(8):
            y=sum((bool(x>>a&x>>b&1)^parity(x&L[i]))<<i
                  for i,(a,b) in enumerate(combinations(range(3),2)))
            img.add(y)
        missing=tuple(x for x in range(8) if x not in img)
        assert all(a^b^c^d for a,b,c,d in combinations(missing,4))
        assert len(set(a^b for a,b in combinations(missing,2)))==len(missing)*(len(missing)-1)//2
        if best is None or len(missing)>len(best[1]):
            best=L,missing
        images[len(img)]+=1
    return {'images':dict(sorted(images.items())), 'max_defect_example':best}


def norm_pairs(m):
    p=find_irreducible(2*m)
    q=1<<m
    full=[power(x,q+1,p) for x in range(q*q)]
    sizes=Counter(full[(q*q)//2:])
    out=sorted(set(full))
    assert sizes[0]==0 and all(sizes[u]+sizes[v]>=2 for u,v in combinations(out,2))
    return len(out)*(len(out)-1)//2


if __name__=='__main__':
    print(dumps(dict(linear_perturbations=512,small=small(),
                     norm_pair_checks=sum(map(norm_pairs,range(1,7)))),sort_keys=True))
