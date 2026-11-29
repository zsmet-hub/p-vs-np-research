"""Fixed-order quadratic counting with a joint suffix-span guard."""
from itertools import combinations, product
from random import Random
from active_quadratic_rank_frontier import Basis


def columns(n, rows):
    cols = {}
    for r, terms in enumerate(rows):
        for term in terms:
            assert 0 <= term < (1 << n) and term.bit_count() <= 2
            cols[term] = cols.get(term, 0) ^ (1 << r)
    return {term: word for term, word in cols.items() if word}


def count(n, rows, guard=True):
    m = len(rows)
    cols = columns(n, rows)
    c = cols.get(0, 0)
    a = [cols.get(1 << i, 0) for i in range(n)]
    b = [[cols.get((1 << i) | (1 << j), 0) if i < j else 0
          for j in range(n)] for i in range(n)]
    mask = (1 << m) - 1

    def lane(j, v):
        return v << ((j+1)*m)

    spaces = []
    dimensions = []
    for t in range(n+1):
        future = Basis([v for term, v in cols.items() if term >> t])
        joint = Basis([a[i] ^ sum(lane(j, b[i][j]) for j in range(t,n))
                       for i in range(t)] + [b[i][j] for j in range(t) for i in range(j)])
        # A linear quotient map; canonical residue is computed with every pivot.
        def quotient(v):
            for k, idx in sorted(future.pivots.items(), reverse=True):
                if v & (1 << (k-1)):
                    v ^= future.rows[idx]
            return v
        image = Basis([quotient(v & mask) for v in joint.rows])
        dimensions.append(len(joint.rows) - len(image.rows))
        spaces.append(future)
    states = {c: 1} if not guard or spaces[0].reduce(c)[0] == 0 else {}
    widths = [len(states)]
    for i in range(n):
        states2 = {}
        delta = a[i] ^ sum(lane(j, b[i][j]) for j in range(i+1,n))
        for q, weight in states.items():
            cross = (q >> ((i+1)*m)) & mask
            shrunk = q ^ lane(i, cross)
            for child in (shrunk, shrunk ^ delta ^ cross):
                if guard and spaces[i+1].reduce(child & mask)[0]:
                    continue
                states2[child] = states2.get(child, 0) + weight
        states = states2
        widths.append(len(states))
    if guard:
        assert all(w <= 1 << r for w, r in zip(widths, dimensions))
    return states.get(0, 0), widths, dimensions


def brute(n, rows):
    return sum(all(sum((x & term) == term for term in row) % 2 == 0
                   for row in rows) for x in range(1 << n))


if __name__ == "__main__":
    polys = [[x for x in (0,1,2,3) if a >> x & 1] for a in range(16)]
    checks = 0
    for rows in product(polys, repeat=3):
        assert count(2, rows)[0] == brute(2, rows)
        checks += 1
    rng = Random(672109)
    for n in range(9):
        terms = [0] + [1 << i for i in range(n)] + [
            (1 << i) | (1 << j) for i,j in combinations(range(n),2)]
        for _ in range(100):
            rows = [[t for t in terms if rng.getrandbits(1)]
                    for _ in range(rng.randrange(9))]
            assert count(n, rows)[0] == brute(n, rows)
            assert count(n, [rows[0] + row for row in rows[1:]] + rows[:1])[0] == brute(n,rows)
            checks += 2
    k = 96
    # Independent quadratic rows, sharing just the last two variables.
    rows = [[1 << i, 3 << k] for i in range(k)]
    ans, widths, dims = count(k+2, rows)
    assert ans == 4 and widths[k] == 2 and max(widths) == 4 and dims[k] == 1
    k_small = 9
    small = [[1 << i, 3 << k_small] for i in range(k_small)]
    assert count(k_small+2,small,False)[1][k_small] == 1 << k_small
    # Monomial span still ignores nonlinear compatibility.
    ans0, widths0, _ = count(2, [[1], [2], [0,3]])
    assert widths0[0] == 1 and ans0 == 0
    print("exhaustive/seeded checks", checks, "; 96-row cut states", widths[k],
          "; peak", max(widths), "; solutions", ans)
