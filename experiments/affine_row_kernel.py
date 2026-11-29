"""Small exact checker for individual binary affine implication certificates.

This is an executable algebra checker, not a verified theorem-prover kernel.
"""
from random import Random
from time import perf_counter

def verify(n, rows, rhs, fixed, chosen):
    if type(chosen) is not int or chosen<=0 or chosen.bit_length()>len(rows):return False
    if type(rhs) is not int or rhs<0 or rhs.bit_length()>len(rows):return False
    if any(type(r) is not int or r<0 or r.bit_length()>n for r in rows):return False
    if any(type(i) is not int or i<0 or i>=n or type(x) is not int or x not in (0,1)
           for i,x in fixed.items()):return False
    lhs=0
    for k,a in enumerate(rows):
        if (chosen>>k)&1:lhs^=a
    if any((lhs>>i)&1 for i in range(n) if i not in fixed):return False
    known=sum(x<<i for i,x in fixed.items())
    return ((lhs&known).bit_count()+(rhs&chosen).bit_count())%2==1

def produce(n,rows,rhs,fixed):
    holes=(1<<n)-1-sum(1<<i for i in fixed)
    known=sum(x<<i for i,x in fixed.items())
    piv={}
    for i,a in enumerate(rows):
        r=a&holes; b=(((rhs>>i)&1)+(a&known).bit_count())&1; p=1<<i
        while r:
            j=r.bit_length()-1
            if j not in piv:
                piv[j]=(r,b,p);break
            s,c,v=piv[j];r^=s;b^=c;p^=v
        if r==0 and b:return p
    return None

def main():
    rng=Random(905510);t=perf_counter();samples=evals=proofs=changes=0
    for _ in range(950):
        n=rng.randrange(9);m=rng.randrange(12)
        rows=[rng.randrange(1<<n) for _ in range(m)];rhs=rng.randrange(1<<m)
        fixed={i:rng.randrange(2) for i in range(n) if rng.randrange(4)==0}
        sat=False
        for x in range(1<<n):
            if all(((x>>i)&1)==v for i,v in fixed.items()):
                evals+=1
                sat|=all(((x&a).bit_count()&1)==((rhs>>j)&1) for j,a in enumerate(rows))
        p=produce(n,rows,rhs,fixed)
        assert (p is None)==sat
        if p is not None:
            assert verify(n,rows,rhs,fixed,p)
            assert not verify(n,rows,rhs,fixed,p|(1<<m))
            assert not verify(n,rows,rhs^(p&-p),fixed,p)
            proofs+=1;changes+=2
        samples+=1
    # Test a large equation set with explicit telescoping certificate.
    n=250
    rows=[(1<<i)^(1<<((i+1)%n)) for i in range(n)]
    assert verify(n,rows,1,{},(1<<n)-1) and produce(n,rows,1,{})==(1<<n)-1
    print('cases',samples,'assignment_checks',evals,'valid_receipts',proofs,
          'rejected_forgery_controls',changes,'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':main()
