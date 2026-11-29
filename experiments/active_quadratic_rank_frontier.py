from itertools import combinations, product
from random import Random


class Basis:
    def __init__(self, vectors):
        self.rows, self.pivots = [], {}
        for v in vectors:
            v, _ = self.reduce(v)
            if v:
                self.pivots[v.bit_length()] = len(self.rows)
                self.rows.append(v)

    def reduce(self, v):
        code = 0
        while v and v.bit_length() in self.pivots:
            i = self.pivots[v.bit_length()]
            v ^= self.rows[i]
            code ^= 1 << i
        return v, code

    def encode(self, v):
        remainder, code = self.reduce(v)
        assert remainder == 0
        return code

    def decode(self, code):
        v = 0
        while code:
            bit = code & -code
            v ^= self.rows[bit.bit_length() - 1]
            code ^= bit
        return v


def count(order, rows, omit=None):
    # Monomials are distinct masks of at most two bits. Mask 0 is 1.
    n, m = len(order), len(rows)
    position = {1 << v: i for i, v in enumerate(order)}
    linear, close = [0] * n, [0] * (n + 1)
    quad = [[0] * n for _ in order]
    constant = 0
    for r, row in enumerate(rows):
        flag = 1 << r
        end = 0
        for term in row:
            if term == 0:
                constant |= flag
            else:
                lo = term & -term
                i = position[lo]
                if term == lo:
                    linear[i] |= flag
                    end = max(end, i + 1)
                else:
                    i, j = sorted((i, position[term ^ lo]))
                    quad[i][j] |= flag
                    end = max(end, j + 1)
        close[end] |= flag

    active = [0] * (n + 1)
    for t in range(n, 0, -1):
        active[t - 1] = active[t] | close[t]
    mask = (1 << m) - 1

    def pack(lanes):
        return sum(v << ((j + 1) * m) for j, v in lanes)

    bases, stats = [], []
    for t, live in enumerate(active):
        cross = [pack((j, quad[i][j] & live) for j in range(t, n))
                 for i in range(t)]
        affine = [linear[i] & live for i in range(t)]
        pairs = [quad[i][j] & live for j in range(t) for i in range(j)]
        basis = Basis([c | a for c, a in zip(cross, affine)] + pairs)
        bases.append(basis)
        stats.append((sum(bool(v) for v in cross), len(Basis(cross).rows),
                      len(Basis(affine + pairs).rows), len(basis.rows)))

    states = {} if constant & close[0] else {0: 1}
    sizes, masses = [len(states)], [sum(states.values())]
    for i in range(n):
        live = active[i + 1]
        keep = live | pack((j, live) for j in range(i + 1, n))
        delta = pack((j, quad[i][j]) for j in range(i + 1, n))
        children = {}
        for key, weight in states.items():
            raw = bases[i].decode(key)
            cross_i = (raw >> ((i + 1) * m)) & mask
            for child in (raw, raw ^ delta ^ linear[i] ^ cross_i):
                if (child ^ constant) & close[i + 1]:
                    continue
                k = bases[i + 1].encode(child & keep)
                children[k] = children.get(k, 0) + weight
        if omit == i + 1:  # Negative test: omit basis bit 0 in the key.
            for k in tuple(children):
                if k & 1 and (k ^ 1) in children:
                    children[k ^ 1] += children.pop(k)
        states = children
        sizes.append(len(states))
        masses.append(sum(states.values()))
    return masses, sizes, stats


def brute(order, rows):
    """At each cut enumerate prefixes satisfying rows already closed."""
    partial, covered, masses = [0], 0, []
    for t in range(len(order) + 1):
        closed = [row for row in rows if all(term & ~covered == 0 for term in row)]
        masses.append(sum(all(sum(p & term == term for term in row) % 2 == 0
                              for row in closed) for p in partial))
        if t < len(order):
            bit = 1 << order[t]
            partial += [p | bit for p in partial]
            covered |= bit
    return masses


def broad(k, m, multi):
    if not multi:
        order = list(range(2 * k))
        return order, [[(1 << i) | (1 << j)
                        for i in range(k) for j in range(k, 2 * k)]], k
    order = list(range(2 * (k + m)))
    h = [3 << (2 * i) for i in range(k)]
    rows = []
    for j in range(m):
        y = 1 << (2 * (k + j))
        rows.append(h + [(1 << (2 * i)) | y for i in range(k)] + [3 * y])
    return order, rows, 2 * k


if __name__ == "__main__":
    rng = Random(50491)
    checks = 0
    for n in range(3, 9):
        units = [1 << i for i in range(n)]
        terms = [0] + units + [x | y for x, y in combinations(units, 2)]
        if n == 3:
            polys = [[v for i, v in enumerate(terms) if mask >> i & 1]
                     for mask in range(1 << len(terms))]
            systems = product(polys, repeat=2)
        else:
            systems = ([[v for v in terms if rng.randrange(2)]
                        for _ in range(rng.randrange(7))] for _ in range(40))
        for rows in systems:
            order = list(range(n))
            rng.shuffle(order)
            assert count(order, rows)[0] == brute(order, rows)
            checks += 1

    for multi in (False, True):
        order, rows, t = broad(2, 2, multi)
        assert count(order, rows)[0] == brute(order, rows)
        k, m = 40, 20
        order, rows, t = broad(k, m, multi)
        masses, sizes, stats = count(order, rows)
        expected = ((2**k + 1) * 3**m + 2**k - 1) * 2**(k - 1) if multi else (
            3 * 2**(2 * k - 2))
        assert masses[-1] == expected
        print("broad", multi, stats[t], sizes[t], max(sizes), 2 * sum(sizes[:-1]))

    for n, rows, t, correct, damaged in (
        (2, [[3]], 1, 3, 4), (4, [[3, 12]], 2, 10, 12)
    ):
        order = list(range(n))
        assert brute(order, rows)[-1] == count(order, rows)[0][-1] == correct
        assert count(order, rows, omit=t)[0][-1] == damaged

    assert count([0, 1], [[1, 3]])[2][1] == (1, 1, 1, 1)
    masses, sizes, stats = count(range(6), [[3, 8], [5, 16], [6, 32]])
    assert stats[3] == (0, 0, 3, 3) and sizes[3] == 5
    k = 12
    rows = [[1 << i, 1 << (i + k)] for i in range(k)]
    masses, sizes, stats = count(range(2 * k), rows)
    assert stats[k] == (0, 0, k, k) and sizes[k] == masses[-1] == 1 << k
    assert count(range(3), [[0, 1], [3], [2, 4], [0, 2, 4]])[0] == [1, 1, 1, 0]
    print("brute-checked systems", checks + 2)
