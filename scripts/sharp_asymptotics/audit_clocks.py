"""Independent occupancy, inverse moment and outward log checks."""
from csv import DictReader
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import comb,prod
from pathlib import Path


def occupancy():
    checked=0
    for j in range(2,5):
        for v in combinations_with_replacement([Q(i,10) for i in range(1,6)],j):
            if sum(v)>1:
                continue
            for b in range(j,9):
                exact=sum((-1)**d*(1-sum(sub))**b
                          for d in range(j+1) for sub in combinations(v,d))
                claimed=prod((b-i)*p/(1+(b-j)*p) for i,p in enumerate(v))
                assert exact>=claimed
                checked+=1
    return checked


def series(x):
    # atanh expansion with rational remainder for 1 <= x <= 2.
    assert 1<=x<=2
    w=(x-1)/(x+1)
    return 2*(sum(w**i/i for i in range(1,31,2))+w**31/(31*(1-w*w)))


def audit(row):
    m,k,r,j,b=map(int,(row[s] for s in ('m','k','r','j','b')))
    lam,d,U=(Q(row[s]) for s in ('rate','d','U'))
    ell=k-r+1
    B=Q(comb(k,r),comb(m,r))
    C=Q(r,m-r+1)/B
    assert 0<d<=1
    if j==1:
        assert d==1
        correction=Q(0)
    else:
        assert 2<=j<=r and j<=b<=k-r+j
        tilt=lam*j/(j-1)
        assert 0<tilt<1/Q(r)
        blind=prod(Q(k-b-i,m-i) for i in range(r-j))
        success=blind*prod(lam*(b-i) for i in range(j))
        cost=Q(1)
        correction=d*(b-j)*lam/j
        for i in range(2,j+1):
            histories=sum(comb(n-1,i-1) for n in range(i,ell+i))
            cost*=(histories+(b-j)*lam)/(1-r*tilt)
        assert C*success*d**j>=cost
    def price(factor,charge):
        x=max(Q(1),d*factor/(ell*C*B))
        p=0
        while x>2:
            p+=1
            x/=2
        log_upper=series(x)+p*series(Q(2))
        return C*(3*ell-1+ell*log_upper+charge)
    reference=price(Q(1,2),correction)
    if j>1:
        reference=min(reference,price(Q(j,2*j+2),j*correction))
    assert U>=reference


if __name__=='__main__':
    root=Path('data/processed/sharp-asymptotics')
    with (root/'clocks.csv').open() as fh:
        rows=list(DictReader(fh))
    assert len(rows)==27
    for row in rows:
        audit(row)
    print('Pooled upper rows',len(rows),'occupancy checks',occupancy())
