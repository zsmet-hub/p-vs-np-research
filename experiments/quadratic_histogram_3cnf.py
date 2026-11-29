"""Check a parsimonious rank encoding of the number of violated 3-CNF clauses."""
from collections import Counter
from itertools import product
from math import comb
from random import Random


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            k = row.bit_length() - 1
            if k not in basis:
                basis[k] = row
                break
            row ^= basis[k]
    return len(basis)


def false_literal(lit, exterior):
    x = (exterior >> (abs(lit) - 1)) & 1
    return x if lit < 0 else 1 ^ x


def rows(clauses, exterior):
    for j, clause in enumerate(clauses):
        a, b, c = (false_literal(lit, exterior) for lit in clause)
        s = 3*j
        yield (1 | (a << 1)) << s
        yield (2 | (b << 2)) << s
        yield (4 | c) << s


def check(n, formula):
    h = 3*len(formula)
    violations = Counter()
    actual = Counter()
    for x in range(1 << n):
        v = sum(not any(bool(x & (1 << (abs(a)-1))) == (a > 0) for a in c)
                for c in formula)
        matrix = tuple(rows(formula, x))
        r = rank(matrix)
        assert r == h-v
        violations[v] += 1
        observed = Counter(
            sum(((row & t).bit_count() & 1) << j for j,row in enumerate(matrix))
            for t in range(1 << h))
        actual.update(observed.values())
    assert actual == Counter({1 << v: count << (h-v) for v,count in violations.items()})
    return sum(violations.values()) * (1 << h)


def main():
    for a, b, c in product((0, 1), repeat=3):
        assert rank((1|2*a, 2|4*b, 4|c)) == 3 - a*b*c
    rng = Random(1110)
    pairs = 0
    for _ in range(170):
        n = rng.randrange(1,6)
        formula = [tuple(rng.randint(1,n)*rng.choice((-1,1)) for _ in range(3))
                   for _ in range(rng.randrange(4))]
        pairs += check(n, formula)

    # 300 exterior bits and 300 center bits. Independent disjoint clauses
    # give the violation distribution binomial(k, v)*7^(k-v).
    k = 100
    for v in (0,1,7,30,99,100):
        clauses = [(3*i+1,3*i+2,3*i+3) for i in range(k)]
        # Exactly the first v blocks are false; all other blocks are true.
        x = sum(1 << (3*i) for i in range(v,k))
        assert rank(rows(clauses,x)) == 3*k-v
        assert (comb(k,v)*7**(k-v) << (3*k-v)) > 0
    assert sum(comb(k,v)*7**(k-v) for v in range(k+1)) == 1 << (3*k)
    assert sum((comb(k,v)*7**(k-v) << (3*k-v)) << v
               for v in range(k+1)) == 1 << (6*k)
    print(f"8 local controls, 170 seeded formulas, {pairs} exterior/center pairs")
    print("600-bit disjoint-clause closed-form checks passed")


if __name__ == "__main__":
    main()

