"""Check the growing-budget boundary using exact finite binomial laws.
Ordinary win counts and first-rare probabilities suffice by linearity.
"""
from fractions import Fraction as Q
from math import comb, isqrt

def clipped(m, p, k):
    """Mean of a binomial clipped at k. Retain the full tail in one term."""
    a,b=p.numerator,p.denominator
    lost=sum((k-i)*comb(m,i)*a**i*(b-a)**(k-1-i) for i in range(k))
    return k-Q(lost*(b-a)**(m-k+1),b**m)

def first(m,p):
    return (1-(1-p)**m)/(m*p)

def check(k,x,p,r):
    m=k*x
    eta=Q(1,m**3)
    l=p*p+r
    h=p+r
    assert l<=h<=1 and 0<p<=Q(1,2) and r<=1-p and r>=0
    # Persistent type vs an iid redraw before every proposal.
    low=p*p*clipped(m,1/(p*x),k)/k+r*first(m,eta)
    high=p*clipped(m,Q(1,x),k-1)/k+(r*first(m,r*eta) if r else 0)
    assert low<=l and l-low<=p*p/isqrt(k)+m*eta
    assert high<=h and h-high<=p*(Q(1,isqrt(k))+Q(1,k))+m*eta
    # Every attainable optimum is also between the displayed lower and
    # this bound, since the other types are unit scores.
    assert (l<=Q(1,4) and h*h==l or
            Q(1,4)<=l<=Q(3,4) and h-l==Q(1,4) or
            l>=Q(3,4) and h==1)
    print(f"k={k:3d} x={x:2d} target=({float(l):.4f},{float(h):.4f}) "
          f"lower=({float(low):.6f},{float(high):.6f})")

if __name__=="__main__":
    for k,x in ((4,8),(16,16),(64,32),(144,48)):
        for p,r in [(Q(1,4),0),(Q(1,2),0),(Q(1,2),Q(1,4)),
                    (Q(1,2),Q(1,2)),(Q(1,4),Q(3,4))]:
            check(k,x,p,r)
