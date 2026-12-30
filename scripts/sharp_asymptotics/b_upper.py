"""Finite full-activation bounds. Derivations and coverage in finite-B.md."""
from collections import deque
from fractions import Fraction as Q
from functools import lru_cache

G=20
S=10**12
N=9000
X=(2,3,5,10,16,32,50,100,256,512,1000)
SLACK={200:(500,250,250,-25000000000),
       300:(600,448,455,-499774697)}


@lru_cache(None)
def sequence():
    # Line A*i-S*(j-1) for each j<i. Slopes and query coordinates increase.
    out=[0]
    hull=deque()
    def value(t,i):
        return t[0]*i-S*(t[1]-1)
    for i in range(1,N+1):
        while len(hull)>=2 and value(hull[1],i)>=value(hull[0],i):
            hull.popleft()
        result=max(0,S+(value(hull[0],i)+i-1)//i) if hull else 0
        assert result>=out[-1]
        out.append(result)
        slope=result-S*G//i
        if hull and slope==hull[-1][0]:
            continue
        while len(hull)>=2:
            a,j=hull[-2]
            b,l=hull[-1]
            if (l-j)*(slope-b)<(i-l)*(b-a):
                break
            hull.pop()
        hull.append((slope,i))
    return tuple(out)


def register(m,k):
    x=Q(m,k)
    values=sequence()
    best=(x,None)
    for j in range(3,16):
        e=Q(j,100)
        E=1/(2*k*e*(1-e))
        if E>=1:
            continue
        c=(1-E)/(x-1)
        gamma=c*(1-e)
        if gamma>=1:
            continue
        for floor in [Q(i,10) for i in (2,3,4,5,6,7,8,9,10,12,15,18,20,25,30,35)]:
            A=1-c*(1-2*e-e/floor)
            if not 0<A<=1:
                continue
            def terms(i):
                T=max(floor,A*G/(gamma*i))
                V=A*values[i]/S
                return 1+T+V/k+E,V+c*x+E
            lo,hi=1,N
            while hi-lo>1:
                i=(lo+hi)//2
                left,right=terms(i)
                if left<right:
                    hi=i
                else:
                    lo=i
            for i in (lo,hi):
                upper=max(terms(i))
                if upper<best[0]:
                    best=upper,(e,c,floor,A,i)
    return best


@lru_cache(None)
def bounds(m,k):
    a=Q(m,k)
    if k==100 and m in SLACK:
        g,alpha,fee,s=SLACK[m]
        a=1/(Q(alpha,g)-Q(s,g*10**6*m))
    b=register(m,k)[0] if k==100 and m<=100000 else Q(m,k)
    return a,min(a,b)


if __name__=='__main__':
    for x in X:
        m=100*x
        print(m,*map(float,bounds(m,100)),register(m,100)[1],flush=True)
