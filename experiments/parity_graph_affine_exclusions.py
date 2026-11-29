"""Certified succinct exclusions for explicit quadratic Boolean parity search."""
from dataclasses import dataclass
from itertools import combinations, product
import json

from parity_graph_excluded_roots import DUMMY, graph, rows_at


def pivots(words):
    out = {}
    for v in words:
        while v:
            b = v.bit_length()-1
            if b not in out:
                out[b] = v
                break
            v ^= out[b]
    return out


def contained(v, base):
    while v:
        b = v.bit_length()-1
        if b not in base:
            return False
        v ^= base[b]
    return True


@dataclass(frozen=True)
class Flat:
    origin: int
    basis: tuple


def certify(n, rows, seed, groups):
    if not 0 <= seed < 1 << n:
        raise ValueError('bad seed')
    if any(len(set(row)) != len(row) or any(not 0 <= s < 1 << n or s.bit_count() > 2
                                            for s in row) for row in rows):
        raise ValueError('canonical quadratic ANF required')
    if sum(max((s.bit_count() for s in row), default=0) for row in rows) >= n:
        raise ValueError('total degree must be strictly below the dimension')

    def is_root(x):
        return all(len(r) % 2 for r in rows_at(rows,x))

    if not is_root(seed):
        raise ValueError('seed not a root')
    certified = []
    for flip, flats in groups:
        if not 0 < flip < 1 << n or not flats:
            raise ValueError('invalid group translation')
        current = []
        for flat in flats:
            a, vs = flat.origin, flat.basis
            if any(not 0 <= v < 1 << n for v in (a,*vs)):
                raise ValueError('out of range flat')
            B = pivots(vs)
            if len(B) != len(vs) or not contained(flip,B):
                raise ValueError('invalid basis or nonpreserving translation')
            if contained(seed ^ a,B):
                raise ValueError('seed excluded')
            tests = [a, *(a^v for v in vs), *(a^v^w for v,w in combinations(vs,2))]
            if not all(is_root(x) for x in tests):
                raise ValueError('flat is not all roots')
            for _, prior in certified:
                for u, W in prior:
                    if contained(a ^ u, pivots((*B.values(),*W.values()))):
                        raise ValueError('cross-group overlap')
            current.append((a,B))
        certified.append((flip,current))
    return certified


def neighbor_graph(n, rows, seed, groups):
    certified = certify(n,rows,seed,groups)
    underlying = graph(n,rows,(seed,))
    def neighbors(vertex):
        result = underlying(vertex)
        if len(result) != 1:
            return result
        x, chosen, side = vertex
        assert chosen == (DUMMY,)*len(rows) and side==0
        for flip,flats in certified:
            if any(contained(x^a,B) for a,B in flats):
                return (*result, (x^flip,chosen,side))
        return result
    return neighbors


def audit():
    vertices = 0
    for n in range(5,9):
        # x_2 x_3 = x_4 = 0. Overlap deliberately allowed within group one.
        rows = [(12,), (16,)]
        groups = [(1,[Flat(0,(1,2)),Flat(0,(1,4))]),
                  (2,[Flat(8,(1,2))])]
        F = {0,1,2,3,4,5,8,9,10,11}
        seed = 32 if n > 5 else 6
        neighbors=neighbor_graph(n,rows,seed,groups)
        for x in range(1<<n):
            enabled = rows_at(rows,x)
            root = all(len(e)%2 for e in enabled)
            for chosen in product(*enabled):
                for side in (0,1):
                    v=(x,chosen,side)
                    links=neighbors(v)
                    assert all(v in neighbors(w) for w in links)
                    assert len(set(links))==len(links) and v not in links
                    assert (len(links)==1)==(root and side==0 and x not in F
                                            and chosen==(DUMMY,)*len(rows))
                    vertices+=1
    groups = [[(2,[Flat(0,(1,))])],[(1,[Flat(6,(1,))])],
              [(1,[Flat(0,(1,12))])],[(1,[Flat(0,(1,2))]),(2,[Flat(0,(2,4))])]]
    for g in groups:
        try:
            neighbor_graph(5,[(12,),(16,)],6,g)
        except ValueError:
            pass
        else:
            raise AssertionError('bad succinct certificate accepted')
    return dict(systems=4, vertices=vertices, rejected=len(groups))


if __name__ == '__main__':
    print(json.dumps(audit(),indent=2))
