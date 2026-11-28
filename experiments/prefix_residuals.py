from collections import Counter

def cnf(n):
    return tuple(c for i in range(1,n+1) for c in ((-i,n+i),(i,-(n+i))))

def restrict(formula, lit):
    out=[]
    for clause in formula:
        if lit in clause:
            continue
        c=tuple(v for v in clause if v != -lit)
        if not c:
            return ((),)
        out.append(c)
    return tuple(sorted(set(out)))

def layer_sizes(n, order):
    layer={cnf(n)}
    sizes=[1]
    for v in order:
        layer={restrict(s, lit) for s in layer for lit in (v,-v)}-{((),)}
        sizes.append(len(layer))
    return sizes

for n in range(1,13):
    blocked=layer_sizes(n,list(range(1,2*n+1)))
    paired=layer_sizes(n,[v for i in range(1,n+1) for v in (i,n+i)])
    assert blocked == [2**min(i,2*n-i) for i in range(2*n+1)]
    assert paired == [1+(i%2) for i in range(2*n+1)]
    print(n, max(blocked), max(paired), sum(blocked), sum(paired))
