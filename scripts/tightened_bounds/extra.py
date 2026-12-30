"""Variable windows, recoverable residual and joint tail with different thresholds."""
from math import comb, exp, log, ceil, prod
from fractions import Fraction as Q
from upper import log_upper


def windows(m,k,r,t,h,code,stretch):
    a=Q(code,100)
    l=k-r+1
    # t ordinary windows of h eligible dates, followed by a final larger one
    z=max(h,ceil(h*float(a)**(-1/r))) if t else h
    w=(h*stretch+99)//100
    b=(z*stretch+99)//100
    f=m-t*w-b
    if f<k or min(z,h)<r*l: return Q(0)
    S=t*a+1
    P=(z+h*(1-a)/a)/(1-a)**t-h*(1-a)/a
    Q0=P-(t*h+z)+(r-1)*l*S
    s=t*h+z-r*l*S
    d=max((1-r*l*a/h)*h/w/comb(f,r-1), (z-r*l)/Q(b*comb(f,r-1)),
          a*l/comb(w,r),Q(l,comb(b,r)),Q0/comb(f,r))
    R=max(1/Q(comb(f,r-1)),a*l/comb(h,r),Q(l,comb(z,r)))
    p=d*comb(m-1,r-1)-((r-1)*s+r*Q0)/f
    assert p>=0 and Q0>=0
    recovery=p if f>=r*l+r and d*comb(f,r)-Q0>=l*p else 0
    return l*(S+recovery)/(comb(k,r)*(R+Q0/comb(f,r)+d))


def variable(m,k,r):
    l=k-r+1
    best=(Q(0),None)
    # Short search for the 27 paper settings.
    for t in range(1,13):
        for code in range(15,91,5):
            for stretch in (100,115,145,200,300,500,800):
                n=(code/100*r*l*m**(r-1))**(1/r)
                for ratio in (.7,.85,.95,1,1.05):
                    h=max(ceil(n*ratio),r*l)
                    if (t+1)*h*stretch/100+k>m: continue
                    q=windows(m,k,r,t,h,code,stretch)
                    if q>best[0]:
                        best=q,(t,h,code,stretch)
    return best


def joint(m,k,r,*,parameters=False):
    l=k-r+1
    C=Q(comb(m,r-1),comb(k,r))
    B=Q(comb(k,r),comb(m,r))
    M=[comb(k,j) for j in range(1,r+1)]
    split=[(k+i)//r for i in range(r)]
    top=float('inf')
    winner=None
    for h in range(2,29):
        for j in range(1,65):
            a=exp(-j/4)/l
            if a<B*C: break
            for fac in (.25,.5,.75,1,1.5,2,3):
                v=[a]+[min(1,fac*l*a/(r*x)) for x in M[1:]]
                ns=[ceil(2*r*h/u) for u in v]
                g=prod(max(n/b,1) for n,b in zip(ns,split))
                score=(2-1/l+log(a/float(B*C))+
                       (sum(x*y for x,y in zip(M[1:],v[1:]))+2*r*exp(-h))/(a*l)
                       +g/float(C*l))
                if score<top:
                    top=score
                    winner=h,[Q.from_float(u) for u in v]
    if parameters: return winner
    if winner is None: return 1/B
    h,v=winner
    a=v[0]
    ns=[ceil(2*r*h/u) for u in v]
    cost=prod(max(Q(n,b),1) for n,b in zip(ns,split))
    err=sum(x*y for x,y in zip(M[1:],v[1:]))+2*r*Q(3,8)**h
    return C*(2*l-1+l*log_upper(a/(B*C))+err/a)+cost
