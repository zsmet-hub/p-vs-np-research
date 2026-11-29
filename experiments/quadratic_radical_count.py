"""Exact radical quotient and Fourier count of small binary quadratic systems."""
from random import Random
from time import perf_counter
from affine_unsat_receipt import Frame,image_kernel,unpack,dot

def gauss(d,evalq):
    c=evalq(0); q=lambda x:evalq(x)^c
    def half(u,v):return q(u^v)^q(u)^q(v)
    vectors=[1<<i for i in range(d)]; exponent=0; sign=c
    while vectors:
        pair=next(((i,j) for i,u in enumerate(vectors)
                   for j in range(i+1,len(vectors)) if half(u,vectors[j])),None)
        if pair is None:
            return 0 if any(map(q,vectors)) else (-1 if sign else 1)<<(exponent+len(vectors))
        i,j=pair;u,v=vectors[i],vectors[j]
        sign^=q(u)&q(v);exponent+=1
        vectors=[w^(u if half(w,v) else 0)^(v if half(w,u) else 0)
                 for h,w in enumerate(vectors) if h not in pair]
    return (-1 if sign else 1)<<exponent

def count(n,c,linear,quad,m,stats):
    nbasis=[1<<i for i in range(n)]
    def f(x):
        ans=c^unpack(x,linear)
        for i,j,p in quad:
            if (x>>i)&1 and (x>>j)&1:ans^=p
        return ans
    pol=[0]*n
    for i,j,p in quad:
        pol[i]^=p<<(j*m);pol[j]^=p<<(i*m)
    _,rad=image_kernel(pol)
    F=Frame(rad);W=[]
    for e in nbasis:
        dependent,_=F.put(e)
        if not dependent:W.append(e)
    T=Frame(f(x)^c for x in rad)
    z=lambda w:T.reduce(f(unpack(w,W)))[0]
    z0=z(0)
    # On the complement the affine hull of the image is spanned by
    # the constant-relative values on weight-one and weight-two vectors.
    xx=[1<<i for i in range(len(W))]
    Z=Frame(z(e)^z0 for e in xx)
    for i,e in enumerate(xx):
        for v in xx[i+1:]:Z.put(z(e^v)^z0)
    stats['max_radical']=max(stats.get('max_radical',0),len(rad))
    stats['max_image']=max(stats.get('max_image',0),len(T))
    if Z.reduce(z0)[0]:return 0
    k=len(Z);stats['max_characters']=max(stats.get('max_characters',0),1<<k)
    Q=lambda w:Z.coords(z(w))
    g=sum(gauss(len(W),lambda w:dot(alpha,Q(w))) for alpha in range(1<<k))
    assert g%(1<<k)==0
    return (g>>k)<<(len(rad)-len(T))

def main():
    rng=Random(161009);t=perf_counter()
    stats={};N=oracle=0
    for _ in range(640):
        n=rng.randrange(8);m=rng.randrange(6)
        c=rng.randrange(1<<m)
        l=[rng.randrange(1<<m) for _ in range(n)]
        a=[(i,j,rng.randrange(1<<m)) for i in range(n) for j in range(i+1,n) if rng.randrange(3)==0]
        expected=0
        for x in range(1<<n):
            q=c^unpack(x,l)
            for i,j,z in a:
                if (x>>i)&1 and (x>>j)&1:q^=z
            expected+=q==0;oracle+=1
        assert count(n,c,l,a,m,stats)==expected
        N+=1
    # m independent quadratics q_i=a_i b_i+z_i, full radical image; one character.
    d=24;n=3*d
    case={}
    assert count(n,0,[0]*(2*d)+[1<<i for i in range(d)],
                 [(i,d+i,1<<i) for i in range(d)],d,case)==1<<(2*d)
    assert case['max_characters']==1 and case['max_image']==d
    print('cases',N,'oracle_assignments',oracle,stats,'control',case,
          'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':main()
