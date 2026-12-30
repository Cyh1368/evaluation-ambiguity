#!/usr/bin/env python3
"""M153F. Construct two systems with identical separate evaluation reports.

An integer design loop proposes the low system's price and scale transitions.
Verification uses the exact rational kernels, with rounding only in the
one-sided probability propagation. Optimality of the proposal is irrelevant.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from bisect import bisect_right
import math
import numpy as np

M=5000
K=100
R=Q(K,M)
BIG=10**10
DEN=10**22


def levels(base,d):
    # Price numerators in units of 1/d. Spacing is finer near the optimum.
    end=(36 if base==0 else 14)
    return ((base*d,)+tuple(range((base+1)*d,end*d))+
            tuple(x*d for x in range(end,61))+
            tuple(x*d for x in (70,80,100,125,150,200,250,500,1000,5000,BIG)))


def kernel(z,d,j,i):
    # Conditional on using price z[j]/d and win scale z[i]/d.
    # Transition to i on success. Split the failure between two neighboring
    # prices to make the next price have the required mean.
    u,v=z[j],z[i]
    assert i>=j>=1 and v>=u>=d
    if v==d:
        return ((i,1),),1
    a=bisect_right(z,((u-d)*v)//(v-d))-1
    if a==len(z)-1: a-=1
    assert a>=0
    gap=z[a+1]-z[a]
    den=v*gap
    up=(u-d)*v-z[a]*(v-d)
    row=((i,d*gap),(a+1,up),(a,(v-d)*gap-up))
    assert all(p>=0 for _,p in row)
    assert sum(p for _,p in row)==den
    assert sum(z[w]*p for w,p in row)==u*den
    assert v*row[0][1]==d*den
    return row,den


def design(z,d,lam,tail=0,end_fee=0):
    # A heuristic optimizes expected active time minus a price per win.
    # Rounding here changes only the choice of admissible system.
    n=len(z)
    unit=10**7
    precision=10**6
    assert (M*unit+int(lam*unit))*precision<2**62
    child=np.zeros((3,n,n),dtype=int)
    w=np.zeros_like(child)
    for j in range(1,n):
        for i in range(j,n):
            row,den=kernel(z,d,j,i)
            for r,(h,num) in enumerate(row):
                child[r,j,i]=h
                w[r,j,i]=num*precision//den
            # Assign at most two missing ticks to the last outcome.
            w[len(row)-1,j,i]+=precision-sum(w[:,j,i])
    old=np.zeros(n,dtype=int)
    nodes=np.arange(n)
    invalid=np.tril_indices(n,-1)
    policy=[]
    for nleft in range(M):
        fee=int((end_fee if nleft<tail else lam)*unit)
        scores=(old[child[0]]-fee)*w[0]+old[child[1]]*w[1]+old[child[2]]*w[2]
        scores[invalid]=-2**62
        win=scores.argmax(axis=1)
        val=(unit+scores[nodes,win]//precision).tolist()
        val[0]=0
        assert 0<=min(val)<=max(val)<=M*unit
        # Can enter a higher state with probability preserving the price,
        # and enter the absorbing base state otherwise.
        to=list(range(n))
        best=n-1
        for j in range(n-2,0,-1):
            if val[j]*(z[best]-z[0])<val[best]*(z[j]-z[0]):
                val[j]=val[best]*(z[j]-z[0])//(z[best]-z[0])
                to[j]=best
            else:
                best=j
        arr=win.tolist()
        policy.append([(a,arr[a]) for a in to])
        old=np.array(val,dtype=int)
    policy.reverse()
    return policy


def path(z,d,policies,start):
    # Componentwise lower bounds on the probabilities of active scales y
    # given initial price z[start]/d. A missing probability tick can never
    # compound into more missing mass at the next time.
    @lru_cache(None)
    def trans(a,i):
        return kernel(z,d,a,i)
    state=[0]*len(z)
    state[start]=DEN
    terms=[]
    for act in policies:
        nxt=[0]*len(z)
        mix=[0]*len(z)
        for j,x in enumerate(state):
            if x==0 or j==0: continue
            a,i=act[j]
            assert 0<j<=a<=i
            mass=x*(z[j]-z[0])//(z[a]-z[0])
            mix[i]+=mass
            row,den=trans(a,i)
            for h,p in row:
                if h: nxt[h]+=mass*p//den
        assert 0<=sum(mix)<=DEN and 0<=sum(nxt)<=DEN
        terms.append([(z[i],mass) for i,mass in enumerate(mix) if mass])
        state=nxt
    return terms


def score(z,d,terms,start,fraction):
    # A fraction of deployments start at 'start', the rest at base.
    assert 0<=fraction<=1
    n=len(z)
    f=[0]+[DEN]*K
    earned=work=0
    for t,row in enumerate(terms):
        cells=[(v,w*fraction.numerator//fraction.denominator) for v,w in row]
        active=sum(w for _,w in cells)
        work+=active
        earned+=f[-1] if z[0]==0 else min(active,f[-1])
        # A(x) is the integral of the win probability over the lowest
        # count x-mass. The two CDF arguments enter monotonically.
        af=[0]
        total=used=i=0
        for x in f[1:]:
            while i<len(cells) and x>=used+cells[i][1]:
                v,w=cells[i]
                total+=d*w//v
                used+=w
                i+=1
            af.append(total+(d*(x-used)//cells[i][0] if i<len(cells) else 0))
        # Each transition has one split and up to three destinations.
        # Allow one tick for scaling and another for division per cell.
        err=4*n*(t+1)+2*n
        f=[0]+[max(0,f[j]-af[j]-err+af[j-1]) for j in range(1,K+1)]
        assert all(a<=b for a,b in zip(f,f[1:]))
    # Prior wins in the rare base state consume capacity with probability
    # at most M/BIG. Bound their conditional future loss by one per step.
    high=Q(earned,M*DEN)-(Q(M,BIG) if z[0]==0 else 0)
    low=R*(z[0]+fraction*(z[start]-z[0]))/d+(1-Q(work,M*DEN) if z[0]==0 else 0)
    return high,low


def compute(base,d,lam,initial,tail=0,end_fee=0):
    z=levels(base,d)
    start=z.index(initial*d)
    policies=design(z,d,lam,tail,end_fee)
    return z,start,path(z,d,policies,start)


CASES=(
    # base, resolution, design price, initial active price, fraction per
    # million, length of alternate ending, alternate ending price.
    (0,6,Q(51,4),14,922739,0,0),
    (1,10,Q(381,100),2,865254,0,0),
    (0,4,Q(51,4),14,882910,13,0),  # weaker terminal control
    (0,4,Q(51,4),14,923003,13,4),
)


def decimal(q,up=False):
    x=(math.ceil if up else math.floor)(q*10**10)
    return f"{x//10**10}.{x%10**10:010d}"


def bounded(mass,scale):
    # A fixed finite alphabet {0,1,scale}. On the high tree, only the
    # active type is assigned to histories with the fewest earlier wins.
    assert scale>=1 and 0<mass<1 and R*scale<1
    unit=mass.denominator*10**18
    ncap=mass.numerator*10**18
    f=[0]+[unit]*K
    total=0
    for _ in range(M):
        total+=min(ncap,f[-1])
        h=[min(ncap,x) for x in f]
        f=[0]+[f[j]+(h[j-1]-h[j])*scale.denominator//scale.numerator
               for j in range(1,K+1)]
    high=Q(total,M*unit)
    low=R*(mass*scale+(1-mass))
    return high,low


def run(out):
    rows=[]
    def record(inputs,high,low):
        assert 1>=high>=low>=R
        row=inputs+[decimal(high),decimal(low,True),decimal(high-low),decimal(high/low)]
        rows.append(row)
        print(*row,flush=True)
    for base,d,lam,initial,ppm,tail,fee in CASES:
        z,start,terms=compute(base,d,lam,initial,tail,fee)
        q=Q(ppm,10**6)
        high,low=score(z,d,terms,start,q)
        record(["price",base,d,str(lam),initial,str(q),tail,fee,BIG],high,low)
    s=Q(6,19)
    c=s/Q(29,1429)
    for mass,scale in [(s,c),(R*c,c),(Q(141423,10**6),Q(10**6,141420))]:
        record(["bounded",1,"","","",str(mass),"","",str(scale)],*bounded(mass,scale))
    assert Q(rows[0][-2])>Q(252,1000)
    assert Q(rows[1][-1])>Q(3812,1000)
    assert Q(rows[-1][-1])>Q(38,10) and Q(rows[-1][-5])<8
    with open(out,"w",newline="") as fp:
        w=csv.writer(fp,lineterminator="\n")
        w.writerow(["model","base","grid","design_fee","initial","mass","tail","tail_fee",
                    "cap","high_lower","low_upper","gap_lower","ratio_lower"])
        w.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True)
    run(p.parse_args().out)
