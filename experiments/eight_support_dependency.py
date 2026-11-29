"""A deterministic counterexample to grouping all exact clique relations into pairs."""
from itertools import combinations
from json import dumps

def parity(x):
    return x.bit_count() & 1

def span(masks):
    out = {0}
    for m in masks:
        out |= {m ^ v for v in out}
    return out

def run(repeat):
    # Vertices have affine truth tables on the eight points of GF(2)^3.
    types = tuple(sum((b ^ parity(u & x)) << x for x in range(8))
                  for u in range(8) for b in range(2))
    assert len(set(types)) == 16
    vertices = types * repeat
    n = len(vertices)
    supports = [sum(((m >> x) & 1) << j for j, m in enumerate(vertices))
                for x in range(8)]
    assert all(s.bit_count() == n//2 for s in supports)
    assert all((a ^ b).bit_count() == n//2 for a, b in combinations(supports, 2))
    # Evaluate every relation directly on every distinct pair of vertices.
    edges = [a & b for a, b in combinations(vertices, 2)]
    assert [r for r in range(256) if not any(parity(r & a) for a in edges)] == [0,255]
    # Symbolic products include same-type products, even with repeat=1.
    product_span = span(a & b for a in types for b in types)
    assert len(product_span) == 128
    return {'n':n, 'edge_columns_checked':len(edges), 'relations_checked':256,
            'symbolic_product_rank':7, 'nonzero_relation_mask':255}

if __name__ == '__main__':
    print(dumps([run(k) for k in (1,2,4,8)], sort_keys=True))
