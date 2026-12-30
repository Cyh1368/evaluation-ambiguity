"""One audit and separate tests. See theory/sharp-asymptotics/separate.md."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

D=10**23
ms=(32,50,100,256,512,1000)


def design(m,d,price,tail=0):
    """Floating-point choices propose a kernel only. The replay below certifies it."""
    import numpy as np
    stop=4*isqrt(m)+10
    z=[d,*range(2*d,stop*d),*(d*v for v in range(stop,stop*2,2)),d*500,d*10000,d*10**10]
    x=np.array(z,dtype=float)/d
    n=len(z)
    a,b=np.triu_indices(n-1)
    a,b=a+1,b+1
    w=x[b]
    residual=(x[a]-1)*w/(w-1)
    h=np.clip(np.searchsorted(x,residual,side='right')-1,0,n-2)
    wei=(residual-x[h])/(x[h+1]-x[h])
    p=1/w
    values=np.zeros(n)
    rows=np.arange(n-1)
    best=np.full((n-1,n-1),-1e30)
    scales=[]
    for j in range(m-1):
        fee=price if j>=tail else (1+(price-1)*j/max(1,tail))
        best[a-1,b-1]=1+(values[b]-fee)*p+(1-p)*(values[h]*(1-wei)+values[h+1]*wei)
        win=best.argmax(axis=1)
        values[1:]=best[rows,win]
        rates=values[1:]/(x[1:]-1)
        fav=rates.argmax()+1
        values[1:fav]=rates[fav-1]*(x[1:fav]-1)
        scales.append((fav,win+1))
    return z,scales[::-1]


def terms(z,scales):
    """Probability masses in units 1/D. Keep only rounded-down transitions."""
    from bisect import bisect_right
    d=z[0]
    state={1:D}
    for fav,win in scales:
        nxt={}
        trials={}
        for j,mass in state.items():
            if not j or not mass:
                continue
            a=max(j,fav)
            portion=mass*(z[j]-d)//(z[a]-d)
            i=int(win[a-1])
            assert i>=a
            trials[i]=trials.get(i,0)+portion
            v=z[i]
            k=min(len(z)-2,bisect_right(z,(z[a]-d)*v//(v-d))-1)
            assert k>=0
            diff=z[k+1]-z[k]
            upper=(z[a]-d)*v-z[k]*(v-d)
            lower=diff*(v-d)-upper
            assert min(upper,lower)>=0
            assert z[i]*d*diff+z[k]*lower+z[k+1]*upper==v*diff*z[a]
            for t,r in ((i,d*diff),(k,lower),(k+1,upper)):
                nxt[t]=nxt.get(t,0)+portion*r//(diff*v)
        yield [(z[i],trials[i]) for i in sorted(trials,reverse=True)]
        state=nxt


def replay(z,rows,r):
    """Assign trials from large to small scale, reserving capacity on all residuals."""
    d=z[0]
    space=D
    reward=0
    for entries in rows:
        available=space
        for v,mass in entries:
            q=min(available,mass*r//D)
            reward+=q
            space-=(q*d+v-1)//v
            available-=q
            if not available:
                break
    return Q(reward+space,D+r)


def tune(m,d,price,tail):
    z,policies=design(m,d,price,tail)
    rows=list(terms(z,policies))
    lo=0
    hi=D
    for _ in range(25):
        i=(2*lo+hi)//3
        j=(lo+2*hi)//3
        if replay(z,rows,i)<replay(z,rows,j):
            lo=i
        else:
            hi=j
    return max((replay(z,rows,i),i) for i in (lo,hi,D))


rs={
    32:96827350497055347205549,
    50:97060026897756167148343,
    100:98477412808785331050881,
    256:98973058011281413675890,
    512:99485475442557182282318,
    1000:99606263383359642595136,
}


def bounds(m,k):
    if k!=1 or m not in rs:
        return Q(1),Q(m,k)
    z,policy=design(m,5,m**.5/2+.8,0)
    lower=replay(z,list(terms(z,policy)),rs[m])
    return lower,Q(m,k)


if __name__=='__main__':
    for m in ms:
        value,u=bounds(m,1)
        print(m,value,float(value),float(u),flush=True)
