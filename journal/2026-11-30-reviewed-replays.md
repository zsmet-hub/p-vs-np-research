# November 30: reviewed finite research replays

These five Python 3.10+ blocks are standalone and use only the standard library. Copy each block to its own file and run it with `python`. Claims are restricted to the displayed constructions or finite census. No result below resolves P vs. NP, and no theorem prover was run for this snapshot.

## GF(256): three-dimensional row-space orbit census

In the polynomial basis modulo x^8+x^4+x^3+x+1, the code enumerates the 97,155 binary 3-spaces, using their seven nonzero elements. Their 381 scalar classes coarsen to 53 scalar/Frobenius classes. The histogram keys are inverse-row affine rank, number of nontrivial ratios appearing three times, and full orbit size divided by 255. The scalar action is free because a scalar stabilizer would have order dividing both 7 and 255.

```python
from itertools import combinations, permutations
from collections import Counter
from math import factorial
def mul(x,y):
    z=0
    while y:
        if y&1:z^=x
        x=(x<<1)^(0x11b if x&128 else 0)
        y>>=1
    return z
T=[[mul(x,y) for y in range(256)] for x in range(256)]
inv=[0]+[r.index(1) for r in T[1:]]
def span(xs):
    S={0}
    for x in xs:S|={x^y for y in S}
    return S
def rank(xs): return len(span(xs)).bit_length()-1
todo=set()
for a,b in combinations(range(1,256),2):
    if b>=a^b:continue
    for c in range(b+1,256):
        if c>=min(c^a,c^b,c^a^b):continue
        todo.add(tuple(sorted((a,b,a^b,c,a^c,b^c,a^b^c))))
assert len(todo)==97155
C=Counter()
while todo:
    Y=min(todo); imgs=set(); Z=Y
    for _ in range(8):
        imgs.update(tuple(sorted(T[s][y] for y in Z)) for s in range(1,256))
        Z=tuple(T[y][y] for y in Z)
    assert imgs<=todo
    todo-=imgs
    n3=sum(n==3 for n in Counter(T[a][inv[b]] for a in Y for b in Y if a!=b).values())
    d=rank([inv[Y[0]]^inv[y] for y in Y[1:]])
    C[d,n3,len(imgs)//255]+=1
assert C=={(4,14,1):1,(5,0,4):3,(5,0,8):6,(6,0,2):2,(6,0,8):32,(6,2,4):1,(6,2,8):2,(6,6,4):2,(6,6,8):4},C
print("orbits",sum(C.values()),sorted(C.items()))
```

## GF(256): two finite spill counterexamples

This replay visits all 65,536 points of the finite multiplication graph for each of two fixed synthetic kernels. Both controls have nonzero off-zero-row class sizes (20, 4, 2, 2), with largest class 20, top-two total 24, and 198 unordered within-class pairs. These controls disprove the old uniform ceilings of 18 for the largest class and 166 for the pair count. No optimality is asserted.

```python
from collections import Counter

def mul(a, b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a & 256:
            a ^= 0x11b
    return z

def bit(a, x):
    return (a & x).bit_count() & 1

def span(basis):
    values = [0]
    for v in basis:
        values += [x ^ v for x in values]
    return values

def pack(x, y, z):
    return x | (y << 8) | (z << 16)

def replay(normals, W, forms, C, B, Y=(1, 2, 8)):
    U = {x for x in range(256) if not any(bit(n, x) for n in normals)}
    assert len(U) == 64
    lift = {x: (W[0] if bit(forms[0], x) else 0)
               ^ (W[1] if bit(forms[1], x) else 0) for x in U}
    assert len(set(lift.values())) == 4
    assert not any(all((c ^ mul(k, y)) in U for y, c in zip(Y, C))
                   for k in range(256))

    rows = span(Y)
    assert len(set(rows)) == 8
    kernel = {pack(u ^ c, y, lift[u] ^ b) for u in U
              for y, c, b in zip(rows, span(C), span(B))}
    assert len(kernel) == 512

    owner = {}
    roots = []
    for x in range(256):
        if x not in owner:
            roots.append(x)
            for d in kernel:
                assert (x ^ d) not in owner
                owner[x ^ d] = x
    assert len(roots) == 16

    count = Counter()
    for y in range(256):
        for x in range(256):
            h = owner.get(pack(x, y, mul(x, y)))
            if h is not None:
                count[y, h] += 1
    assert all(count[0, h] == 16 for h in roots)
    assert all(sum(count[y, h] for h in roots) == (4 if y in rows else 0)
               for y in range(1, 256))

    spill = sorted((sum(count[y, h] for y in rows[1:]) for h in roots),
                   reverse=True)
    scores = spill[0], sum(spill[:2]), sum(t * (t - 1) // 2 for t in spill)
    return [t for t in spill if t], scores

if __name__ == "__main__":
    result = replay((28, 7), (27, 237), (250, 64), (0, 0, 5), (38, 64, 0))
    assert result == ([20, 4, 2, 2], (20, 24, 198))
    print(result)
    neighbor = replay((28, 142), (96, 142), (38, 2), (0, 0, 6), (106, 135, 0))
    assert neighbor == result
    print(neighbor)
```

## Binary coordinate bases: two optional probes suffice for a failure

In the displayed eight-dimensional binary model with fixed core axes a through e, each named plane must be spanned by two members of a common basis and each probe may use at most two basis vectors. The code checks witnesses for the three pairs of planes and for either single optional-probe deletion. With all three planes imposed, their intersections force f and g to be axes. The two optional probes lie outside the span of a through g and must therefore both use the one remaining axis. Their sum could then use at most two axes, but equals a+f+g, which uses three. This is one explicit obstruction in the fixed-core model, not a census.

```python
from itertools import combinations
a,b,c,d,e,f,g,z=(1<<i for i in range(8))
C=[{b,f,b^f},{a,g,a^g},{f,g,f^g}]
probes=[e,e^a,f,z,a^f^g^z]
def audit(extra,cuts,ps):
    B=[a,b,c,d,e]+extra
    code={0}
    for x in B: code|={y^x for y in code}
    assert len(code)==256
    assert all(sum(x in C[j] for x in B)==2 for j in cuts)
    small={0,*B,*[x^y for x,y in combinations(B,2)]}
    assert set(ps)<=small
for B,idx in [([f,g^a,g^z^a],(0,1)),([f,f^g,z^a],(0,2)),([g,f^g,z^a],(1,2))]:
    audit(B,idx,probes)
audit([f,g,z],range(3),probes[:-1])
audit([f,g,a^f^g^z],range(3),probes[:-2]+probes[-1:])
assert (probes[-1]^probes[-2])==a^f^g
print("All five witness bases checked; joint obstruction by weight-three sum")
```

## Anchored weighted path: prefix losses occur at distinct steps

On one six-edge synthetic path, the counts at the three tested stages are 684, 552 and 432. The two losses are 132 and 120. Lower load at a later cut does not repair a prefix that already exceeded its cap. The code exhausts all 720 orders for this fixture, not arbitrary path instances.

```python
from itertools import permutations,combinations
ws=(2,2,2,3,3,2)
Z=set(range(1,7))
C=12
a=3
def E(s):
    return sum(w for i,w in enumerate(ws) if ((i==0 or i in s)!=(i+1 in s)))
def D(s): return E(s)+a-ws[0]+2*ws[0]*(1 in s)
assert [E({1,4}),E({1,4,5}),D({1,4}),D({1,4,5})]==[8,7,13,12]
def loads(order,fn):
    return all(fn(set(order[:i]))<=C for i in range(1,len(order)+1))
def n(k):
    return sum(loads(p,E) and loads(p[:k],D) for p in permutations(Z))
l2=l3=0
for S in map(set,combinations(Z,3)):
    F=sum(E(S)<=C and all(E(S|set(p[:i]))<=C for i in range(1,len(p)+1)) for p in permutations(Z-S))
    NE=sum(loads(p[:-1],E) for p in permutations(S))
    ND=sum(loads(p[:-1],D) for p in permutations(S))
    l2+=F*(NE-ND)
    l3+=F*ND*(D(S)>C)
assert (l2,l3)==(n(0)-n(2),n(2)-n(3)) and l2>0
print("counts and losses",n(0),n(2),n(3),l2,l3)
```

## GF(16): three entropy fixtures, not a global optimum

Here the kernel dimension is 5 and the quotient rank is 7. Histograms index all cosets, including h[0] for empty ones. The first fixture has the lowest Shannon entropy of the three, about 6.5389097656 bits. The code compares integer products exactly; displayed logarithms are only for readability. This does not independently establish exhaustive coverage or a global minimum.

```python
from collections import Counter
from fractions import Fraction
from math import log2
def multiply(a,b):
    c=0
    for i in range(4):
        if (b>>i)&1: c^=a<<i
    for i in range(6,3,-1):
        if (c>>i)&1: c^=19<<(i-4)
    return c
def span(bs):
    out=[0]
    for b in bs:out += [b^x for x in out]
    assert len(out)==len(set(out))
    return out
def profile(bs):
    K=span(bs)
    labels=Counter(min((x|(y<<4)|(multiply(x,y)<<8))^k for k in K) for x in range(16) for y in range(16))
    h=Counter(labels.values())
    h[0]=128-len(labels)
    assert sum(h.values())==128 and sum(i*n for i,n in h.items())==256
    return dict(h)
cases=[((2049,514,260,8,16),{0:28,1:8,2:56,3:8,4:28}),((2817,1538,4,1040,32),{0:23,1:19,2:43,3:27,4:13,5:1,6:1,7:1}),((1025,514,4,8,256),{0:28,2:72,4:28})]
products=[]
for bs,h in cases:
    assert profile(bs)==h
    prod=1
    for i,n in h.items():
        if i:prod*=i**(i*n)
    products.append(prod)
    print(sorted(h.items()),8-log2(prod)/256)
assert products==[2**336*3**24,2**196*3**87*5**5*7**7,2**368]
assert products[0]>max(products[1:])
assert products[0]*4**256>11**256
```
