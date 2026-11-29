"""Measure an avoidable cubic cost of dense per-node meet witnesses."""
from json import dumps

from compact_receipt import CountPlan, comb_tree, decode_and_verify, encode


def coordinate_interfaces(generators, tree, q):
    # A valid affine chart has already been checked; this checks the
    # extra representation hypothesis, not the validity of that chart.
    if any(type(g) != int or g < 0 or g.bit_length() > q
           or g.bit_count() > 1 for g in generators):
        raise ValueError('expected zeros or one-hot generators')
    stack, children, inside, seen = [], [], [], set()
    for x in tree:
        if x is None:
            if len(stack) < 2:
                raise ValueError('invalid tree')
            r,l = stack.pop(),stack.pop()
            children.append((l,r))
            inside.append(inside[l] | inside[r])
        else:
            if type(x) != int or not 0 <= x < len(generators) or x in seen:
                raise ValueError('invalid leaf')
            seen.add(x)
            children.append(None)
            inside.append(generators[x])
        stack.append(len(inside)-1)
    if (len(stack) != 1 or len(seen) != len(generators)
            or inside[-1] != (1 << q)-1):
        raise ValueError('incomplete inventory')
    outside = [0]*len(inside)
    for v in reversed(range(len(inside))):
        if children[v] is not None:
            l,r = children[v]
            outside[l],outside[r] = (outside[v] | inside[r], outside[v] | inside[l])
    return [(u.bit_count(), (u & o).bit_count()) for u,o in zip(inside,outside)]


def run(q, paired):
    n = q*(2 if paired else 1)
    generators = tuple(1 << i for i in range(q) for _ in range(2 if paired else 1))
    rows = [(1 << (2*i)) | (1 << (2*i+1)) for i in range(q)] if paired else []
    tree = comb_tree(n)
    plan = CountPlan(n,rows,0,[],tree)
    ks = coordinate_interfaces(generators,tree,q)
    tables = plan.receipt()
    assert ks == [(len(node[0]), rule[0])
                  for node,rule in zip(plan.nodes,plan.rules,strict=True)]
    assert tables == [
        [(key, 1 << (k-d)) for key in range(1<<d)] for k,d in ks
    ]
    payload,bits = encode(n,rows,0,[],tree,tables,1<<q)
    assert decode_and_verify(n,rows,0,[],payload) == (True,1<<q)
    nodes = len(ks)
    width = max(d for _,d in ks)
    assert width == int(paired)
    if not paired:
        assert bits == n*(n+1)//2 + 8*n - 2 + n*(n-1).bit_length()
    return dict(q=q,n=n,model='paired' if paired else 'free',
                nodes=nodes,width=width,table_bits=bits,
                inverse_bits=nodes*q*q)


if __name__ == '__main__':
    try:
        coordinate_interfaces((1,2,3),[0,1,None,2,None],2)
    except ValueError:
        pass
    else:
        raise AssertionError('misapplied set rule to dependent generator set')
    print(dumps([run(q,paired) for q in (2,4,8,16,32,64,128)
                 for paired in (False,True)],sort_keys=True))
