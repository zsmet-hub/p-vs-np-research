"""Polynomial target feasibility for explicitly listed local choices on at most two rows."""
from collections import deque
from itertools import product
from random import Random


def choose(m, columns, target):
    """Return one vector per local set with the specified XOR, or None."""
    roots = list(range(m))

    def root(u):
        while roots[u] != u:
            roots[u] = roots[roots[u]]
            u = roots[u]
        return u

    def bits(x):
        return [i for i in range(m) if x >> i & 1]

    choices, linked, resources = [], [], []
    for j, col in enumerate(columns):
        a = min(col)
        mask = 0
        for c in col:
            mask |= c ^ a
        if len(col) == 3:
            missing = next(c for c in (0, *[1 << i for i in bits(mask)], mask)
                           if (c ^ a) not in col)
            a ^= missing ^ mask
        opts = {c ^ a for c in col}
        choices.append(a)
        target ^= a
        if len(opts) == 2:
            v = max(opts)
            if v.bit_count() == 2:
                u, w = bits(v)
                roots[root(u)] = root(w)
                linked.append((j, v))
            else:
                resources.append((j, (v,)))
        elif len(opts) == 3:
            resources.append((j, tuple(sorted(opts - {0}))))
        elif len(opts) == 4:
            for u in bits(mask):
                resources.append((j, (1 << u,)))

    odd = set()
    for u in bits(target):
        odd ^= {root(u)}
    incident = {u: [] for u in odd}
    for r, (_, opts) in enumerate(resources):
        for v in opts:
            u = root(v.bit_length()-1)
            if u in incident:
                incident[u].append((r, v))
    matching, other = {}, {}
    for start in sorted(odd):
        queue = deque([start])
        seen = {start}
        previous = {}
        last = None
        while queue and last is None:
            u = queue.popleft()
            for r, v in incident[u]:
                if r in previous:
                    continue
                previous[r] = u, v
                if r not in matching:
                    last = r
                    break
                nxt = matching[r]
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        if last is None:
            return None
        while last is not None:
            u, v = previous[last]
            old = other.get(u)
            matching[last] = u
            other[u] = last
            last = old
    for r, u in matching.items():
        j = resources[r][0]
        v = next(v for rr, v in incident[u] if rr == r)
        choices[j] ^= v
        target ^= v

    # Find linked edges for the remaining even discrepancy.
    pivots = {}
    for j,v in linked:
        selected = 1 << j
        while v and v.bit_length() in pivots:
            row, e = pivots[v.bit_length()]
            v, selected = v ^ row, selected ^ e
        if v:
            pivots[v.bit_length()] = v, selected
    selected = 0
    while target:
        v, e = pivots[target.bit_length()]
        target, selected = target ^ v, selected ^ e
    for j,v in linked:
        if selected >> j & 1:
            choices[j] ^= v
    assert all(v in col for v,col in zip(choices,columns))
    return choices


def image(cols):
    out = {0}
    for c in cols:
        out = {a ^ b for a,b in product(out,c)}
    return out


def xor(values):
    out = 0
    for v in values:
        out ^= v
    return out


def main():
    rng = Random(824611)
    tests = 0
    for _ in range(460):
        m = rng.randrange(1,8)
        cols = []
        for _ in range(rng.randrange(9)):
            support = sorted(rng.sample(range(m), rng.randrange(min(m,2)+1)))
            universe = [sum(1 << v for j,v in enumerate(support) if t >> j & 1)
                        for t in range(1 << len(support))]
            cols.append(set(rng.sample(universe,rng.randrange(1,len(universe)+1))))
        out = image(cols)
        for t in range(1 << m):
            ans = choose(m,cols,t)
            assert (ans is not None) == (t in out)
            if ans is not None:
                assert xor(ans) == t
            tests += 1
    # Same component can be reached through two endpoints of one resource.
    assert choose(2,[{0,3},{0,1,2}],1) is not None
    # Both odd components cannot use the same resource.
    assert choose(2,[{0,1,2}],3) is None
    # A complete local set really supplies two independent resources.
    assert choose(2,[{0,1,2,3}],3) == [3]
    print(f"460 varied local systems, {tests} exhaustive target comparisons and three controls")


if __name__ == "__main__":
    main()
