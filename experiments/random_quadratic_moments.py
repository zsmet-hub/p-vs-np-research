"""Exact small Reed-Muller evaluation ranks and quadratic count moments."""
from itertools import combinations
from math import comb
from fractions import Fraction
from time import perf_counter
from affine_unsat_receipt import Frame

def evalrow(x,n):
    bits=[(x>>i)&1 for i in range(n)]
    v=1|(x<<1)
    for j,(a,b) in enumerate(combinations(bits,2),n+1):v|=(a&b)<<j
    return v

def flats3(n):
    if n<3:return 0
    N=1<<n
    return (N//8)*((N-1)*(N-2)*(N-4)//(7*6*4))

def rank_counts(n,t):
    N=1<<n
    ev=[evalrow(i,n) for i in range(N)]
    ranks={}
    for s in combinations(ev,t):
        a=len(Frame(s));ranks[a]=ranks.get(a,0)+1
    predicted={} if t>N else {t:comb(N,t)}
    if min(t,N)>=8:
        bad=flats3(n)*comb(N-8,t-8)
        if bad:
            predicted[t-1]=bad
            predicted[t]-=bad
            if not predicted[t]:del predicted[t]
    assert ranks==predicted,(n,t,ranks,predicted)
    return sum(ranks.values())

def polynomials(n):
    N=1<<n; e=[evalrow(i,n) for i in range(N)]
    return [sum(((a&f).bit_count()%2==0)<<i for i,a in enumerate(e))
            for f in range(1<<(n+1+comb(n,2)))]

def main():
    t=perf_counter()
    rows=sum(rank_counts(n,s) for n in range(5) for s in range(min(11,1<<n)+1))
    pol=polynomials(3); samples=0; moments=[0]*9
    for a in pol:
        for b in pol:
            s=(a&b).bit_count()
            for j in range(9):moments[j]+=comb(s,j)
            samples+=1
    for j in range(9):
        pred=Fraction(comb(8,j),4**j)
        if j==8:pred+=Fraction(1,4**7)-Fraction(1,4**8)
        assert Fraction(moments[j],samples)==pred
    print('point_subsets',rows,'explicit_systems',samples,
          'moment_8',Fraction(moments[8],samples),'elapsed_seconds',round(perf_counter()-t,3))
if __name__=='__main__':main()
