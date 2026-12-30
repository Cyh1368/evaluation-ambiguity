"""Full-activation linked bonus bound, plus a family of pooled witnesses."""
from fractions import Fraction as Q
from math import isqrt


def bonus(m,k):
    # 2+c, where c exp(1+c) >= (m-2*k)/k.
    lo,hi=Q(0),Q(200)
    for _ in range(19):
        c=(lo+hi)/2
        w=1+(1+c)/2**18
        # floor every square at 10^-12
        for _ in range(18):
            w=Q(int(w*w*10**12),10**12)
        if c*w*k>=m-2*k: hi=c
        else: lo=c
    return 2+hi


def pooled(m,k):
    best=Q(1)
    for start in (1,2,3,4,6,8,12,16,24,32,64,128):
        for b in (1,2,3,4,6,8,12,20,32):
            for scale in (100,105,110,120,130,150,175,200):
                c=start
                left=m-k
                total=Q(0)
                while left>=k*(1+c):
                    n=min(left,(scale*k*(1+c)+99)//100)
                    mu=Q(n,c+1)
                    var=mu*c/(c+1)
                    d=var+(mu-k)**2
                    sd=Q(1+isqrt(int(d*10**16)),10**8)
                    fill=(mu+k-sd)/(2*k)
                    best=max(best,(1+start*(total+fill))/(1+start))
                    nxt=c+(c+b-1)//b
                    total+=fill*(1-Q(c,nxt))
                    c=nxt
                    left-=n
    return best


def two(m,k):
    """Two blocks with one early bit and a flat conditional late price."""
    best=(Q(1),None)
    for n in range(k//4,m-k+1,k//4):
        def wins(t,z):
            mu=t/z
            d=mu*(1-1/z)+(mu-k)**2
            return (mu+k-Q(1+isqrt(int(d*10**16)),10**8))/2
        for i in range(1,40):
            a=1+Q(i,10)
            first=(a-1)*wins(n,a)
            for j in range(i+1,65):
                b=1+Q(j,10)
                p=(a-1)/(b-1)
                value=((1-p)*(k+first)+p*b*wins(m-n,b))/(a*k)
                if value>best[0]: best=value,(n,a,b)
    return best
