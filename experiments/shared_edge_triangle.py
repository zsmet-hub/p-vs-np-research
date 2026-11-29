"""Exact controls for two screened quadratic-support triangles sharing an edge."""
from fractions import Fraction
from itertools import product
from math import comb
import json

ALL = 31


def parity_constraints(pattern):
    """Column order: shared edge, two other edges of each triangle."""
    return ((pattern & 7).bit_count() % 2 == 0
            and (pattern & 25).bit_count() % 2 == 0)


def masked_row_ie(rows, p):
    q = p / (1-p)
    z = (1-p)**rows
    allowed = [a for a in range(32) if parity_constraints(a)]
    ie = sum((-1)**(5-s.bit_count()) *
             sum(q**a.bit_count() for a in allowed if a & ~s == 0)**rows
             for s in range(32))
    return ie * (z/(1-z))**5


def direct_column_sum(m, num, den):
    weights = [num**i.bit_count() * (den-num)**(m-i.bit_count())
               for i in range(1 << m)]
    active = range(1, 1 << m)
    ways = {}
    for u, v in product(active, repeat=2):
        ways[u ^ v] = ways.get(u ^ v, 0) + weights[u]*weights[v]
    return Fraction(sum(weights[w]*ways.get(w, 0)**2 for w in active),
                    sum(weights[w] for w in active)**5)


def support_counts():
    # Independent cover enumeration for the first active row multiplicities.
    poly = {}
    nonempty = [a for a in range(1,32) if parity_constraints(a)]
    for depth in (1,2,3,4):
        coeff = {}
        for words in product(nonempty, repeat=depth):
            used = 0
            for word in words:
                used |= word
            if used == ALL:
                total_weight = sum(word.bit_count() for word in words)
                coeff[total_weight] = coeff.get(total_weight, 0) + 1
        poly[depth] = coeff
    assert not poly[1]
    assert min(poly[2]) == 6 and poly[2][6] == 4
    assert min(poly[3]) == 7 and poly[3][7] == 24
    assert min(poly[4]) == 9
    return poly


if __name__ == "__main__":
    coeff = support_counts()
    checks = 0
    for rows in range(1, 9):
        for a,b in ((1,10),(1,5),(1,2),(3,4)):
            assert masked_row_ie(rows, Fraction(a,b)) == direct_column_sum(rows,a,b)
            checks += 1
    # Leading coefficient for m rows chooses three positions and 24 arrangements.
    for m in range(3, 30):
        assert comb(m, 3) * coeff[3][7] == 4*m*(m-1)*(m-2)
    print(json.dumps({"probability_checks":checks,"cover_polynomials":coeff}, indent=2))
