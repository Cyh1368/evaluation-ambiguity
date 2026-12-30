"""Late switch to a rare lottery. See finite-B.md."""
from fractions import Fraction as Q
from math import comb


def lower(m,k):
    best=Q(1)
    if k!=100 or m>1000:
        return best
    n=k-1
    f=m-n
    # n early units, then a lottery paying b or rare. Take j early units
    # on live trajectories, all n otherwise. Available always for every j<=n.
    for g in range(max(10,int(6*f/k)),int(15*f/k)+15):
        b=Q(g,10)
        if b<1: continue
        den=g**f
        counts=[comb(f,i)*10**i*(g-10)**(f-i) for i in range(0,k+1)]
        remaining=den
        num=0
        for lim in range(1,k+1):
            remaining-=counts[lim-1]
            num+=remaining
            high=(1-1/b)*m+(k-lim)/b+Q(num,den)
            low=k+(1-1/b)*f
            best=max(best,high/low)
    return best
