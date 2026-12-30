"""Independent parameter checks for variable windows, rotation and bonus bounds."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from math import comb,ceil
from csv import DictReader
import numpy as np
import extra
import bonus


def variable(m,k,r):
    bound,params=extra.variable(m,k,r)
    if not params:
        assert bound==0
        return 0
    t,h,code,stretch=params
    a=Q(code,100)
    ell=k-r+1
    final=max(h,ceil(h*float(a)**(-1/r)))
    # Work backwards window by window. All values expressed in common mass units.
    P=0
    empty=0
    singles=0
    high=0
    calendar=[]
    for i in range(t,-1,-1):
        n=final if i==t else h
        z=Q(1) if i==t else a
        P=n if i==t else n+P/(1-z)
        blank=z*(P-n+ell*(r-1))
        isolated=n-r*ell*z
        grouped=z*ell
        empty+=blank
        singles+=isolated
        high+=grouped
        calendar.append((n,ceil(n*Q(stretch,100)),isolated,grouped))
    assert P==empty+singles+high
    f=m-sum(w for _,w,_,_ in calendar)
    density=empty/comb(f,r)
    cap=Q(1,comb(f,r-1))
    for n,w,isolated,grouped in calendar:
        density=max(density,isolated/(w*comb(f,r-1)),grouped/comb(w,r))
        cap=max(cap,grouped/comb(n,r))
    # Count residual mass by number of earlier labels. Their final dates are
    # exchangeable before the group clue.
    residual=[density*comb(m-f,i)*comb(f,r-i) for i in range(r+1)]
    residual[0]-=empty
    residual[1]-=singles
    residual[r]-=high
    assert min(residual)>=0
    p=sum((r-i)*mass for i,mass in enumerate(residual))/f
    if f>=r*ell+r and residual[0]>=ell*p:
        residual[0]-=ell*p
        assert sum((r-i)*mass for i,mass in enumerate(residual))/(f-r*ell)==p
        high+=ell*p
    assert bound==high/((density+cap+empty/comb(f,r))*comb(k,r))
    return 1


def rotate():
    count=0
    with open('data/processed/tightened-bounds/rotate.csv') as fh:
        for row in DictReader(fh):
            m,k,d,p,a,gain=map(int,(row[key] for key in ('m','k','scale','prob','mass','gain')))
            assert 0<p<=10**6 and 0<=a<=d<=10**12
            # Exact tick arithmetic using probability masses. Any wins rounded
            # up in production are excess transfers into the next count state.
            weights=np.zeros(k+1,dtype=np.int64)
            weights[0]=d
            score=0
            for _ in range(m):
                cdf=weights[:-1].cumsum()
                assigned=np.minimum(weights[:-1],np.maximum(0,a-cdf+weights[:-1]))
                score+=int(assigned.sum())
                moved=(assigned*p+999999)//1000000
                weights[:-1]-=moved
                weights[1:]+=moved
            assert score==gain and min(weights)>=0 and sum(weights)==d
            count+=1
    return count


def linked():
    with localcontext() as ctx:
        ctx.prec=70
        for x in (2,3,5,10,16,32,50,100,256,512,1000,10**72):
            c=bonus.bonus(x*100,100)-2
            y=D(c.numerator)/c.denominator
            assert y*(1+y).exp()>=x-2


if __name__=='__main__':
    linked()
    print('Variable designs',sum(variable(16*x,16,r) for x in
          (2,4,10,50,256,1000,16384,100000,1000000) for r in (2,3,4)),flush=True)
    print('Rotating certificates',rotate())
