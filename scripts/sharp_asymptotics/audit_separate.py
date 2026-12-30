"""Independent one-audit witness replay. Reuse only design and cohort choices."""
from bisect import bisect_right
from fractions import Fraction as Q
from math import ceil
from collections import defaultdict
import separate


def audit(z,policies,r,D):
    d=z[0]
    assert z[1]==2*d and all(u<v for u,v in zip(z,z[1:])) and 0<=r<=D
    states={1:D}
    income=0
    used=0
    knots=0
    for minimum,scale in policies:
        nextmass=defaultdict(int)
        trials=defaultdict(int)
        for before,mass in states.items():
            if not mass or before==0:
                continue
            promoted=max(int(minimum),before)
            ratio=Q(z[before]-d,z[promoted]-d)
            assert ratio*z[promoted]+(1-ratio)*d==z[before]
            amount=int(mass*ratio)
            win=int(scale[promoted-1])
            assert win>=promoted and z[win]>d
            trials[z[win]]+=amount
            p=Q(d,z[win])
            price=(z[promoted]-d)/(1-p)
            assert z[0]<=price<=z[-1]
            low=min(bisect_right(z,price)-1,len(z)-2)
            q=(price-z[low])/(z[low+1]-z[low])
            kernel=[(p,win),((1-p)*q,low+1),((1-p)*(1-q),low)]
            assert min(v for v,_ in kernel)>=0
            assert sum(v for v,_ in kernel)==1
            assert sum(v*z[i] for v,i in kernel)==z[promoted]
            for v,i in kernel:
                nextmass[i]+=int(v*amount)
            knots+=1
        states=nextmass
        assert sum(trials.values())<=D
        capacity=D-used
        for price in sorted(trials,reverse=True):
            audit=min(capacity,int(Q(r*trials[price],D)))
            income+=audit
            used+=ceil(Q(audit*d,price))
            capacity-=audit
        assert used<=D
    return Q(income+D-used,D+r),knots


def main():
    for m in separate.ms:
        fee=m**.5/2+.8
        value=separate.bounds(m,1)[0]
        verified,count=audit(*separate.design(m,5,fee,0),separate.rs[m],separate.D)
        assert value==verified
        print('Separate',m,'transitions',count,'bound',float(verified),flush=True)


if __name__=='__main__':
    main()
