"""Direct binomial shortfall check for the limiting rare-branch witness."""
from fractions import Fraction as Q
from math import comb
import rare


def audit(m):
    k=100
    n=m-k+1
    best=Q(1)
    arg=None
    for v in range(max(10,6*n//k),15*n//k+15):
        unit=v**n
        a=0
        b=0
        for take in range(1,k+1):
            i=take-1
            prob=comb(n,i)*(v-10)**(n-i)*10**i
            a+=prob
            b+=i*prob
            # Fast branch value is the deterministic cap less shortfall.
            live=(k-take)*unit*10+v*(take*(unit-a)+b)
            dead=(v-10)*unit*m
            ratio=Q(live+dead,unit*(v*k+(v-10)*n))
            if ratio>best:
                best=ratio
                arg=(v,take)
    assert best==rare.lower(m,100)
    print('Rare branch',m,arg,float(best))


if __name__=='__main__':
    for m in (200,300,500,1000):
        audit(m)
