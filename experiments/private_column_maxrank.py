"""Maximum rank for independently specialized affine columns over F2."""
from collections import deque
from itertools import product
from random import Random


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    return len(pivots)


def specialize(columns):
    # Each column is (constant, sequence of private-bit coefficients).
    # Ground elements are (column index, private-setting mask, column vector).
    ground = [(j, b, a ^ v) for j, (a, vs) in enumerate(columns)
              for b, v in [(0, 0), *((1 << i, u) for i, u in enumerate(vs))]]
    I = set()
    while True:
        inside = sorted(I)
        outside = [j for j in range(len(ground)) if j not in I]
        used = {ground[e][0] for e in I}
        base = [ground[e][2] for e in inside]
        parent = {v: None for v in outside if rank([*base, ground[v][2]]) == len(I)+1}
        queue = deque(parent)
        end = None
        while queue:
            v = queue.popleft()
            if v not in I:
                color = ground[v][0]
                if color not in used:
                    end = v
                    break
                nxt = (u for u in inside if ground[u][0] == color)
            else:
                reduced = [ground[u][2] for u in inside if v != u]
                nxt = (u for u in outside if rank([*reduced, ground[u][2]]) == len(I))
            for u in nxt:
                if u not in parent:
                    parent[u] = v
                    queue.append(u)
        if end is None:
            break
        v = end
        while v is not None:
            I.symmetric_difference_update((v,))
            v = parent[v]
        assert len({ground[u][0] for u in I}) == rank(ground[u][2] for u in I) == len(I)
    result = [0]*len(columns)
    for e in I:
        col, mask, _ = ground[e]
        result[col] = mask
    return len(I), result


def value(col, mask):
    a, vs = col
    for i, v in enumerate(vs):
        if mask >> i & 1:
            a ^= v
    return a


def max_brute(columns):
    return max(rank(value(c,b) for c,b in zip(columns, bits))
               for bits in product(*(range(1 << len(vs)) for _,vs in columns)))


def main():
    rng = Random(607532)
    for _ in range(480):
        m, k = rng.randrange(1, 8), rng.randrange(7)
        cols = [(rng.randrange(1 << m), [rng.randrange(1 << m)
                 for _ in range(rng.randrange(3))]) for _ in range(k)]
        r, spec = specialize(cols)
        assert r == rank(value(c,b) for c,b in zip(cols,spec)) == max_brute(cols)
    # Greedy choice can fail: first color can give e1 or e2, second only e1.
    cols = [(1,[3]),(1,[])]
    assert specialize(cols) == (2,[1,0])
    # Illegally privatizing a shared bit yields a rank not realizable.
    shared_as_private = [(0,[1]),(2,[2])]
    assert specialize(shared_as_private)[0] == 2
    assert max(rank(value(c,b) for c in shared_as_private) for b in (0,1)) == 1
    m = 120
    dense = [(1 << i, [(1 << m)-1]) for i in range(m)]
    # Explicit full-rank dense example with complete row interaction graph.
    r, spec = specialize(dense)
    assert r == rank(value(c,b) for c,b in zip(dense,spec)) == m
    print("480 exact optimum comparisons, greedy/shared-bit controls, 120-row dense specialization")


if __name__ == "__main__":
    main()
