"""Exact finite fixtures for a local-sampling bottleneck on theta graphs."""
from itertools import combinations, product
import json


def construction(ell):
    edges, paths = [], []
    nxt = 2
    for length in (2*ell, 2*ell, ell):
        path = [0, *range(nxt, nxt+length-1), 1]
        nxt += length-1
        paths.append(((1 << length)-1) << len(edges))
        edges.extend(zip(path, path[1:]))
    return edges, paths, (1 << ell)-1 | (((1 << ell)-1) << (2*ell))


def incidence(edges, z):
    out = 0
    for e,(u,v) in enumerate(edges):
        if (z >> e) & 1:
            out ^= (1 << u) | (1 << v)
    return out


def fibers(z, m):
    alphabets = [(3,) if (z >> i) & 1 else (0,1,2) for i in range(m)]
    return [sum(pair << (2*i) for i,pair in enumerate(row))
            for row in product(*alphabets)]


def crawl(raw, cap):
    unseen = set(raw)
    todo = [unseen.pop()]
    while todo:
        x = todo.pop()
        live = {y for y in unseen if (x ^ y).bit_count() <= cap}
        todo.extend(live)
        unseen -= live
    return not unseen


def check(ell):
    edges, (a,b,c), z0 = construction(ell)
    assert len(set(map(frozenset, edges))) == len(edges)
    m = len(edges)
    assert m == 5*ell
    labels = (z0, z0 ^ a ^ c, z0 ^ b ^ c, z0 ^ a ^ b)
    rhs = incidence(edges, z0)
    assert {z for z in range(1 << m) if incidence(edges,z) == rhs} == set(labels)
    f = list(map(int.bit_count, labels))
    assert f == [2*ell,3*ell,3*ell,2*ell]
    dist = [(i,j,(u ^ v).bit_count())
            for (i,u),(j,v) in combinations(enumerate(labels),2)]
    assert {(i,j) for i,j,d in dist if d <= 3*ell} == {(0,1),(0,2),(1,3),(2,3)}
    sizes = [3**(m-w) for w in f]
    if ell <= 2:
        raw = [fibers(z,m) for z in labels]
        assert list(map(len,raw)) == sizes
        assert crawl(sum(raw, []), 3*ell)
        for i,j,d in dist:
            assert min((u ^ v).bit_count() for u in raw[i] for v in raw[j]) == d
    return dict(ell=ell, edges=m, raw_states=sum(sizes), fiber_sizes=sizes,
                min_move_cap=3*ell, raw_enumerated=ell<=2)


if __name__ == "__main__":
    print(json.dumps([check(l) for l in (1,2,3)],indent=2))
