"""Verify an explicit reduction of 3-CNF to private-column target feasibility."""
from collections import Counter
from itertools import product
from random import Random


def build(clauses):
    # Positive integers are positive literals; negative integers are negative.
    # A column is (constant bit vector, single private-bit coefficient vector).
    clauses = list(clauses)
    literals = {abs(lit) for clause in clauses for lit in clause}
    if clauses:
        while len(clauses) <= len(literals):
            clauses.append(clauses[0])
    columns = []
    last = {}
    target = (1 << len(clauses))-1
    nrows = len(clauses)
    for c, clause in enumerate(clauses):
        for lit in clause:
            k = len(columns)
            columns.append([0, 1 << c])
            v, neg = abs(lit), int(lit < 0)
            if v in last:
                prev, prev_neg = last[v]
                columns[prev][0] ^= 1 << nrows
                columns[k][0] ^= 1 << nrows
                target |= (neg ^ prev_neg) << nrows
                nrows += 1
            last[v] = (k, neg)
    return columns, target, nrows


def original(clauses, n):
    return sum(all(any(((a >> (abs(lit)-1)) & 1) ^ (lit < 0) for lit in clause)
                   for clause in clauses) for a in range(1 << n))


def image_count(columns, target):
    image = {0: 1}
    for a, v in columns:
        nxt = Counter()
        for (s, ways), u in product(image.items(), (0, 0, a, a ^ v)):
            nxt[s ^ u] += ways
        image = nxt
    return image.get(target, 0)


def main():
    rng = Random(9030251)
    controls = [([], 0), ([[]], 0), ([[1], [-1]], 1), ([[1, -1]], 1),
                ([[1, 1], [-1]], 1), ([[2], [-3, 1]], 4)]
    samples = controls[:]
    for _ in range(260):
        n = rng.randrange(1,5)
        clauses = [tuple(rng.choice((-1,1))*rng.randrange(1,n+1) for _ in range(rng.randrange(1,4)))
                   for _ in range(rng.randrange(1,5))]
        samples.append((clauses,n))
    accepted = 0
    for f,n in samples:
        cols,t,m = build(f)
        observed = image_count(cols,t)
        direct = original(f,n)
        result = observed > 0
        assert result == (direct > 0)
        if direct:
            used = len({abs(lit) for clause in f for lit in clause})
            c = max(len(f), used+1) if f else 0
            assert observed == (direct >> (n-used)) * (1 << (len(cols)-c))
        assert all((a | v).bit_count() <= 3 for a,v in cols)
        assert all(sum(((a|v)>>r)&1 for a,v in cols) <= 3 for r in range(m))
        if f:
            assert len(cols) < m
        accepted += result
    print(f"{len(samples)} exact image comparisons; {accepted} satisfiable, {len(samples)-accepted} unsatisfiable")


if __name__ == "__main__":
    main()
