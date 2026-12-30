"""Recover the calibrated reserve estimate and check both inverse functions."""
from csv import DictReader
from fractions import Fraction as Q
from math import comb,prod
from pathlib import Path


def positive_log_upper(x):
    if x<=1:
        return Q(0)
    def atanh(z):
        w=(z-1)/(z+1)
        assert 0<=w<=Q(1,3)
        return 2*(sum(w**i/i for i in range(1,53,2))+w**53/(53*(1-w*w)))
    whole=0
    while x>2:
        x/=2
        whole+=1
    return atanh(x)+whole*atanh(Q(2))


def check(row,clock):
    m,k,r,n,mode=[int(row[s]) for s in ('m','k','r','n','mode')]
    assert k<=n<m
    j,b=int(clock['j']),int(clock['b'])
    d,rate=Q(clock['d']),Q(clock['rate'])
    ell=k-r+1
    C=Q(comb(m,r-1),comb(k,r))
    if mode==10:
        cutoff=d/(2*ell)
        extra=d*(b-j)*rate/j
    else:
        assert mode==11 and j>=2
        cutoff=d*j/(2*(j+1)*ell)
        extra=d*(b-j)*rate
    # Exact late success bound, offset by the score policy's remaining
    # guaranteed drift, computed as a finite geometric sum.
    late=prod(Q(n-i,m-i) for i in range(r))
    decay=Q(ell-1,ell)
    reserve=sum(decay**t for t in range(1,min(n,400)+1))/ell
    E=late*m/(ell*r)-reserve
    h=max(Q(0),cutoff*n/r-1)
    slope=Q(j-1,j) if j>=2 else Q(1)
    if h<2:
        slope=Q(0)
    log_upper=Q(row['log_bound'])
    W=Q(row['W_bound'])
    assert log_upper>=positive_log_upper(Q(m,n))
    assert W>=0
    if h:
        assert W>0
        # At s=W the derivative numerator for the interior objective
        # must be nonpositive to certify an upper bound on the root.
        assert positive_log_upper(h/W)<=W+1+E-slope*(1+1/h)
    cap=max(Q(0),E-slope+W)
    assert Q(row['U'])>=C*(3*ell-1+ell*(log_upper+cap)+extra)


if __name__=='__main__':
    root=Path('data/processed/sharp-asymptotics')
    def key(row):
        return tuple(row[t] for t in ('m','k','r'))
    with (root/'clocks.csv').open() as fh:
        clocks={key(row):row for row in DictReader(fh)}
    assert len(clocks)==27
    with (root/'suffix.csv').open() as fh:
        for row in DictReader(fh):
            check(row,clocks.pop(key(row)))
    assert not clocks
    print('Verified reserve correction in 27 cells.')
