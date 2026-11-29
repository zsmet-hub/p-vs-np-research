from collections import Counter
from itertools import combinations
from random import Random

# A form is (rows, weight). Each row is (coefficient mask, RHS).
def reduce_rows(rows):
    pivots = {}
    for a, b in rows:
        while a:
            k = a.bit_length()-1
            if k not in pivots:
                pivots[k] = (a, b)
                break
            c, d = pivots[k]
            a, b = a ^ c, b ^ d
        else:
            if b:
                return None
    return tuple(pivots.values())

def prepare(n, forms):
    live, H, expected = [], Counter(), [0, 0]
    for rows, weight in forms:
        red = reduce_rows(rows)
        q = 0
        if red is not None:
            live.append((red, weight))
            q = 1 << (n-len(red))
        H[weight] += (1 << n)-q
        expected[0] += q
        expected[1] += weight*q
    return live, H, expected

def value(x, rows):
    return sum((((x & a).bit_count() & 1) ^ b) << j
               for j, (a, b) in enumerate(rows))

def brute(n, forms):
    H, B, BW = Counter(), 0, 0
    for x in range(1 << n):
        fibers, shift, load = Counter(), 0, 0
        for rows, weight in forms:
            y = value(x, rows)
            fibers[y << shift] += weight
            load += y == 0
            shift += len(rows)
        H.update(fibers.values())
        B, BW = max(B, load), max(BW, fibers[0])
    return H, B, BW

def stacked(n, forms):
    live, H, _ = prepare(n, forms)
    basis = reduce_rows((a, 0) for rows, _ in live for a, _ in rows)
    bits = [1 << (a.bit_length()-1) for a, _ in basis]
    for y in range(1 << len(bits)):
        x = sum(bit for j, bit in enumerate(bits) if y >> j & 1)
        weight = sum(w for rows, w in live if value(x, rows) == 0)
        if weight:
            H[weight] += 1 << (n-len(bits))
    return +H, len(bits)

def inversion(n, forms, B):
    live, H, _ = prepare(n, forms)
    E = {}
    for j in range(min(B, len(live))+1):
        for S in combinations(range(len(live)), j):
            red = reduce_rows(row for i in S for row in live[i][0])
            E[S] = 0 if red is None else 1 << (n-len(red))
    feasible = sum(q > 0 for q in E.values())
    links = [[] for _ in live]
    for S in E:
        for j, i in enumerate(S):
            links[i].append((S, S[:j] + S[j+1:]))
    for stage in links:
        for S, T in stage:
            E[T] -= E[S]
            assert E[T] >= 0
    assert sum(E.values()) == 1 << n
    for S, count in E.items():
        if S and count:
            H[sum(live[i][1] for i in S)] += count
    return +H, feasible

def audit(n, forms):
    H, B, BW = brute(n, forms)
    live, _, (load, weighted_load) = prepare(n, forms)
    w = max((len(rows) for rows, _ in live), default=0)
    assert len(live) <= B << w
    assert load <= B << n and weighted_load <= BW << n
    assert sum(weight for _, weight in live) <= BW << w
    HH, rho = stacked(n, forms)
    HI, feasible = inversion(n, forms, B)
    assert H == HH == HI
    return H, B, rho, feasible

audit(0, [])
audit(0, [((), 3), (((0,1),), 9), ((), 7)])
audit(3, [(((3,1), (5,0)), 1 << 70),
          (((6,1), (3,1)), 11),  # Same flat, different equations.
          (((0,1), (7,0)), 5), ((), 2)])

rng = Random(819)
for _ in range(150):
    n = rng.randrange(6)
    forms = [(tuple((rng.randrange(1 << n), rng.randrange(2))
                    for _ in range(rng.randrange(5))),
              rng.choice([1, 2, 5, 1 << 45]))
             for _ in range(rng.randrange(9))]
    audit(n, forms)

B, w = 2, 2
nodes = (1 << w)-1
tree_forms = []
for group in range(B):
    for leaf in range(1 << w):
        node, rows = 0, []
        for j in range(w):
            bit = leaf >> j & 1
            rows.append((1 << (group*nodes+node), bit))
            node = 2*node+1+bit
        tree_forms.append((tuple(rows), 1 << len(tree_forms)))

H, load, rho, feasible = audit(B*nodes, tree_forms)
assert (len(tree_forms), load, rho, feasible) == (8, 2, 6, 25)
assert sum(j.bit_count() == B for j in H) == 16

tagged = audit(2, [(((1,0),), 1), (((2,0),), 1)])[0]
untagged = Counter()
for x in range(4):
    untagged.update(Counter((x & 1, x >> 1)).values())
assert tagged == Counter({1:6, 2:1}) and untagged == Counter({1:4, 2:2})
print("150 random instances and all structured controls passed")
