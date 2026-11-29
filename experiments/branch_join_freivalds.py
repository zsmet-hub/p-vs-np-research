"""Can a randomized integer-vector check verify the exact Walsh join slices?"""
from random import Random
from time import perf_counter
from branch_join_strassen import basis,vecs,walsh,value

def verify_product(A,B,C,random_bit,rounds):
    for _ in range(rounds):
        r=[random_bit() for _ in B[0]]
        rhs=[sum(x for x,y in zip(row,r) if y) for row in B]
        for a,c in zip(A,C):
            if sum(x*y for x,y in zip(a,rhs))!=sum(x for x,y in zip(c,r) if y):
                return False
    return True

def case(U,V,O,rng,stats):
    I=U&V;D=O&{a^b for a in U for b in V};J=D&I
    D1=U&{x^y for x in V for y in O};D2=V&{x^y for x in U for y in O}
    jb=basis(J);ib=basis(I,jb)
    ab=basis(D1&D,jb)[len(jb):];bb=basis(D2&D,jb)[len(jb):]
    cb=basis(D,jb+ab+bb)[len(jb+ab+bb):]
    def split(x):
        u=next(u for u in U if u^x in V)
        return u,u^x
    spl=[split(x) for x in cb]
    bas1=basis(D1,ib+ab+[x for x,_ in spl]);bas2=basis(D2,ib+bb+[y for _,y in spl])
    p1=vecs(bas1);p2=vecs(bas2)
    assert len(p1)==len(D1) and len(p2)==len(D2)
    iz1={p:i for i,p in enumerate(p1)};iz2={p:i for i,p in enumerate(p2)}
    f=[rng.randrange(8)-2 for _ in p1];g=[rng.randrange(8)-2 for _ in p2]
    j,t,a,b,c=map(len,(jb,ib,ab,bb,cb))
    w1=[walsh(f[z::1<<t]) for z in range(1<<t)]
    w2=[walsh(g[z::1<<t]) for z in range(1<<t)]
    oracle=[0]*len(D)
    all_splits=[split(v) for v in jb+ab+bb+cb]
    for x,u in enumerate(f):
        for y,v in enumerate(g):
            if (x^y)&((1<<t)-1):continue
            p=sum((value(x,iz1[l])^value(y,iz2[r]))<<i for i,(l,r) in enumerate(all_splits))
            oracle[p]+=u*v
    def checks(out,rounds):
        for eta in range(1<<j):
            o=walsh(out[eta::1<<j]); zs=range(eta,1<<t,1<<j)
            for gamma in range(1<<c):
                A=[[w1[z][u|(gamma<<a)] for z in zs] for u in range(1<<a)]
                B=[[w2[z][v|(gamma<<b)] for v in range(1<<b)] for z in zs]
                H=[[o[u|(v<<a)|(gamma<<(a+b))] for v in range(1<<b)] for u in range(1<<a)]
                if not verify_product(A,B,H,lambda:rng.getrandbits(1),rounds):return False
        return True
    assert checks(oracle,3)
    bad=oracle[:];bad[rng.randrange(len(bad))]+=1
    stats['forgeries_rejected']+=not checks(bad,20)
    stats['valid']+=1;stats['oracle_cells']+=len(D)
    stats['full_nontrivial_rectangles']+=bool(a and b and t>j)
def main():
    rng=Random(881920);t=perf_counter()
    stats=dict(valid=0,forgeries_rejected=0,oracle_cells=0,full_nontrivial_rectangles=0)
    for _ in range(420):
        n=rng.randrange(1,7)
        def sp():return set(vecs(basis(rng.randrange(1<<n) for _ in range(rng.randrange(n+1)))))
        case(sp(),sp(),sp(),rng,stats)
    case(set(vecs([1,2,4,8])),set(vecs([4,8,16,32])),set(vecs([1,2,16,32])),rng,stats)
    assert stats['forgeries_rejected']==stats['valid']
    # Worst-case single bad column passes half the single-round random vectors.
    assert sum(verify_product([[0]],[[0,0]],[[1,0]],iter(r).__next__,1)
               for r in [(0,0),(0,1),(1,0),(1,1)])==2
    print(stats,'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':main()
