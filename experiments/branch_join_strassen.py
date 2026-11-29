"""Small exact algebra audit, not an asymptotic solver or speed benchmark."""
from random import Random
from time import perf_counter

def vecs(b):
    vs = [0]
    for v in b:
        vs += [v ^ x for x in vs]
    return vs

def basis(vs, init=()):
    b = list(init)
    s = set(vecs(b))
    for v in sorted(vs):
        if v not in s:
            b.append(v)
            s |= {x ^ v for x in s}
    return b

def value(f, coordinate):
    return (f & coordinate).bit_count() & 1

def walsh(a):
    h = 1
    while h < len(a):
        for i in range(0,len(a),2*h):
            for j in range(i,i+h):
                x,y=a[j],a[j+h]
                a[j],a[j+h]=x+y,x-y
        h *= 2
    return a

def blocks(A,B,m,stats):
    side=1<<m
    def strassen(X,Y):
        n=len(X)
        if n==1:
            return [[X[0][0]*Y[0][0]]]
        stats['strassen_internal']+=1
        h=n//2
        def quad(Z):
            return [ [r[j:j+h] for r in Z[i:i+h]] for i,j in [(0,0),(0,h),(h,0),(h,h)] ]
        def add(U,V,sgn=1):
            return [[u+sgn*v for u,v in zip(x,y)] for x,y in zip(U,V)]
        a,b,c,d=quad(X); e,f,g,h0=quad(Y)
        p=strassen(add(a,d),add(e,h0)); q=strassen(add(c,d),e)
        r=strassen(a,add(f,h0,-1)); s=strassen(d,add(g,e,-1))
        t=strassen(add(a,b),h0); u=strassen(add(c,a,-1),add(e,f))
        v=strassen(add(b,d,-1),add(g,h0))
        w=add(add(add(p,s),t,-1),v); x=add(r,t)
        y=add(q,s); z=add(add(add(p,q,-1),r),u)
        return [a+b for a,b in zip(w,x)]+[a+b for a,b in zip(y,z)]
    out=[[0]*len(B[0]) for _ in A]
    for i in range(0,len(A),side):
        for j in range(0,len(B[0]),side):
            for k in range(0,len(B),side):
                block=strassen([row[k:k+side] for row in A[i:i+side]],
                               [row[j:j+side] for row in B[k:k+side]])
                for r,row in enumerate(block):
                    for c,val in enumerate(row):
                        out[i+r][j+c]+=val
    return out

def audit(U1,U2,O,rng,stats):
    I=U1&U2
    D1=U1 & {a^b for a in U2 for b in O}
    D2=U2 & {a^b for a in U1 for b in O}
    D=O & {a^b for a in U1 for b in U2}
    J=I&D
    jb=basis(J); ib=basis(I,jb)
    ab=basis(D&D1,jb)[len(jb):]; bb=basis(D&D2,jb)[len(jb):]
    cb=basis(D,jb+ab+bb)[len(jb)+len(ab)+len(bb):]
    def split(v):
        a=next(a for a in sorted(U1) if a^v in U2)
        return a,a^v
    p1,p2=(list(z) for z in zip(*(split(v) for v in cb))) if cb else ([],[])
    b1=basis(D1,ib+ab+p1); b2=basis(D2,ib+bb+p2)
    assert len(set(vecs(b1))) == len(D1) and len(set(vecs(b2))) == len(D2)
    assert len(b1)>=len(ib)+len(ab)+len(cb) and len(b2)>=len(ib)+len(bb)+len(cb)
    ix1={v:i for i,v in enumerate(vecs(b1))}
    ix2={v:i for i,v in enumerate(vecs(b2))}
    t,j,a,b,c=map(len,[ib,jb,ab,bb,cb])
    f1=[rng.randrange(8)-2 for _ in D1]; f2=[rng.randrange(8)-2 for _ in D2]
    q1=[[f1[z|(p<<t)] for p in range(1<<(len(b1)-t))] for z in range(1<<t)]
    q2=[[f2[z|(p<<t)] for p in range(1<<(len(b2)-t))] for z in range(1<<t)]
    q1=list(map(walsh,q1)); q2=list(map(walsh,q2))
    fs=[[0]*(1<<(a+b+c)) for _ in range(1<<j)]
    for eta in range(1<<j):
        zs=range(eta,1<<t,1<<j)
        for g in range(1<<c):
            A=[[q1[z][u|(g<<a)] for z in zs] for u in range(1<<a)]
            B=[[q2[z][v|(g<<b)] for v in range(1<<b)] for z in zs]
            out=blocks(A,B,min(a,b,t-j),stats)
            for u,row in enumerate(out):
                for v,val in enumerate(row):
                    fs[eta][u|(v<<a)|(g<<(a+b))]=val
    got=[0]*len(D)
    for eta,row in enumerate(fs):
        for p,num in enumerate(walsh(row)):
            assert num%len(row)==0
            got[eta|(p<<j)]=num//len(row)
    getsp=[split(v) for v in jb+ab+bb+cb]
    expected=[0]*len(D)
    for f,u in enumerate(f1):
        for g,v in enumerate(f2):
            if (f^g)&((1<<t)-1): continue
            r=sum((value(f,ix1[x])^value(g,ix2[y]))<<h for h,(x,y) in enumerate(getsp))
            expected[r]+=u*v
    assert got==expected, (b1,b2,jb,ab,bb,cb,got,expected)
    stats['cases']+=1; stats['cells']+=len(D)
    stats['mixed_kernel_coupling']+=bool(c and a and b and t>j)

def main():
    rng=Random(741021)
    stats=dict(cases=0,cells=0,strassen_internal=0,mixed_kernel_coupling=0)
    start=perf_counter()
    for _ in range(750):
        n=rng.randrange(1,8)
        sp=lambda: set(vecs(basis(rng.randrange(1<<n) for _ in range(rng.randrange(n+1)))))
        audit(sp(),sp(),sp(),rng,stats)
    # Saturate the three independent axes; add overlap J and diagonal coupling.
    for a,b,e,c,j in [(3,3,3,0,0),(2,2,2,1,1),(1,3,2,2,1),(0,0,0,0,0)]:
        seq=iter(1<<i for i in range(a+b+e+2*c+j))
        group=lambda n:[next(seq) for _ in range(n)]
        A,B,I,P,Q,J=map(group,(a,b,e,c,c,j))
        audit(set(vecs(A+I+P+J)),set(vecs(B+I+Q+J)),
              set(vecs(A+B+J+[x^y for x,y in zip(P,Q)])),rng,stats)
    print(stats, 'elapsed_seconds', round(perf_counter()-start,3))
if __name__=='__main__':
    main()
