"""Alternating exact reductions for explicit binary quadratic systems."""
from random import Random
from time import perf_counter
from affine_unsat_receipt import Frame,image_kernel,unpack,dot
from quadratic_radical_count import count

def eval_f(c,L,H,x):
    y=c^unpack(x,L)
    for i,j,a in H:
        if ((x>>i)&(x>>j))&1:y^=a
    return y

def change(c,L,H,X,offset=0,quot=None):
    def at(x):
        v=eval_f(c,L,H,offset^x)
        return v if quot is None else quot.reduce(v)[0]
    d=len(X); z=at(0); ls=[at(e)^z for e in X]
    hs=[]
    for i in range(d):
        for j in range(i+1,d):
            x=at(X[i]^X[j])^z^ls[i]^ls[j]
            if x:hs.append((i,j,x))
    return z,ls,hs

def radical(n,m,H):
    pol=[0]*n
    for i,j,p in H:
        pol[i]^=p<<(j*m);pol[j]^=p<<(i*m)
    return image_kernel(pol)[1]

def simplify(n,m,c,L,H,mode='both'):
    log=[];bonus=0
    while True:
        if mode!='radical':
            Q=[a for _,_,a in H]
            K=image_kernel([sum(((a>>j)&1)<<i for i,a in enumerate(Q)) for j in range(m)])[1]
            constraints=[sum(dot(k,a)<<i for i,k in enumerate(K)) for a in L]
            rhs=sum(dot(k,c)<<i for i,k in enumerate(K))
            x,X=image_kernel(constraints,rhs)
            if x is None:return None,log
            if len(X)<n:
                log.append(('affine',n-len(X)))
                c,L,H=change(c,L,H,X,x);n=len(X)
                continue
        if mode!='affine':
            R=radical(n,m,H)
            if R:
                T=Frame(eval_f(c,L,H,r)^c for r in R)
                bonus+=len(R)-len(T);X=[];B=Frame(R)
                for i in range(n):
                    dep,_=B.put(1<<i)
                    if not dep:X.append(1<<i)
                log.append(('radical',len(R),len(T)))
                c,L,H=change(c,L,H,X,quot=T);n=len(X)
                continue
        return (n,c,L,H,bonus),log

def total(info,m):
    if info is None:return 0
    n,c,L,H,f=info
    return count(n,c,L,H,m,{})<<f

def run():
    rng=Random(742205); elapsed=perf_counter();reads=0; modes=('affine','radical','both')
    rounds={k:0 for k in modes};zero=0
    for _ in range(460):
        n=rng.randrange(8);m=rng.randrange(6); c=rng.randrange(1<<m)
        L=[rng.randrange(1<<m) for _ in range(n)]
        H=[(i,j,rng.randrange(1<<m)) for i in range(n) for j in range(i+1,n) if rng.randrange(3)==0]
        target=sum(eval_f(c,L,H,x)==0 for x in range(1<<n));reads+=1<<n;zero+=target==0
        for mode in modes:
            info,log=simplify(n,m,c,L,H,mode)
            assert total(info,m)==target
            rounds[mode]+=len(log)
    m=32;n=m+2
    L=[0]+[1<<i for i in range(m)]+[0]
    H=[(0,i+2,1<<i) for i in range(m)]
    a,log=simplify(n,m,0,L,H,'affine')
    assert not log and a[0]==n # No affine combination initially.
    a,log=simplify(n,m,0,L,H)
    assert a[0]==0 and total(a,m)==4 and len(log)==m+1
    # Radical alone cannot touch q=(x,xy); affine conditioning fixes x.
    a,log2=simplify(2,2,0,[1,0],[(0,1,2)],'radical')
    assert not log2 and a[0]==2
    a,log2=simplify(2,2,0,[1,0],[(0,1,2)])
    assert a[0]==0 and total(a,2)==2
    print('cases',460,'assignments',reads,'zero',zero,'mode_passes',rounds,
          'cascade_passes',len(log),'elapsed_seconds',round(perf_counter()-elapsed,3))
if __name__=='__main__':run()
