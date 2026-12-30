"""Integer lower and upper Bellman recursions plus finite checks on the proof.
Run with Python 3.11 or newer. No input traces, network or random outcomes.
"""
from fractions import Fraction as Q
from math import comb, sqrt, exp
from pathlib import Path
import csv
import sys
from random import Random

if not __debug__:
    raise RuntimeError('Checks require assertions.')

def block(length, scale, after, up):
    v = after.copy()
    for _ in range(length):
        # A zero may always be skipped. Round every Bellman update outward.
        for j in range(len(v)-1, 0, -1):
            gain = max(0, scale*UNIT + v[j-1]-v[j])
            v[j] += (gain + up*(scale-1))//scale
    return v

UNIT = 10**14
def budgets(up):
    def mix(a,b):
        return [(3*x+4*y+6*up)//7 for x,y in zip(a,b)]
    def first(v):
        return block(1500,15,v,up)
    a,b = (block(3500,s,[0]*151,up) for s in (35,500))
    return first(mix(a,b)), mix(first(a), first(b))

def linked(out):
    bounds = [budgets(up) for up in (0,1)]
    rows = []
    for i,name in enumerate(('late','early')):
        lo,hi = [arm[i] for arm in bounds]
        k = next(k for k,v in enumerate(lo) if v >= 4000*UNIT)
        assert k == (134,91)[i] and hi[k-1] < 4000*UNIT
        for j in (k-1, k, 100):
            a,b = lo[j],hi[j]
            assert b-a <= 5001 and a <= b
            rows.append([name,j,a,b,UNIT*5000])
            print(name,j,format(a/(5000*UNIT),'.12f'),format(b/(5000*UNIT),'.12f'))
    with (out/'decision.csv').open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['cue','k','lower_num','upper_num','denominator'])
        w.writerows(rows)

def stopping_test():
    # Random finite *laws* on four state chains, evaluated exactly (no sampling of policies).
    rng = Random(221)
    hits = 0
    for k in (1,2,3,5):
        for m in (2*k+2, 6*k+1, 15*k+2):
            for case in range(8):
                # Generate conditional lotteries. A successful score can reveal a new state.
                state = range(4)
                row = [[(rng.choice((1,2,3,12,50,250)),rng.randrange(4),
                         3 if case%2 and t==1 else rng.randrange(4)) for i in state] for t in range(m)]
                if case%2:
                    for t in range(2,m):
                        row[t][3]=(100,3,3)
                    row[1][0]=(100,3,0)
                    row[0][0]=(1,0,0)
                # Backwards: value given state, and excess with cutoff 2 on final block.
                V = [[[Q(0)]*(k+1) for i in state] for t in range(m+1)]
                tail = [Q(0)]*4
                for t in reversed(range(m)):
                    nxt = []
                    for i,(z,a,b) in enumerate(row[t]):
                        p = Q(1,z)
                        v,u = V[t+1][a],V[t+1][b]
                        for j in range(1,k+1):
                            V[t][i][j]=p*max(v[j],z+v[j-1])+(1-p)*u[j]
                        nxt.append(p*(max(0,z-2)+tail[a])+(1-p)*tail[b])
                    tail = nxt
                    if t==m-2*k:
                        for i in state:
                            w = V[t][i][-1]
                            assert tail[i] <= 2*(w-k)+w/k
                # Stress the stopping identity even when its threshold is crossed often.
                level = Q((3,8,12,24)[case%4]*k,2)
                mass = [Q(1),Q(0),Q(0),Q(0)]
                A=D=q=jump=before=Q(0)
                for t in range(m-2*k):
                    nxt=[Q(0)]*4
                    for i,(z,a,b) in enumerate(row[t]):
                        for j,p,y in ((a,Q(1,z),z),(b,1-Q(1,z),0)):
                            weight=mass[i]*p
                            v=V[t+1][j]
                            adv=max(0,y+v[k-1]-v[k])
                            assert y<=adv+v[k]/k
                            D+=weight*adv
                            before+=weight*max(0,y-level/k)
                            if v[k]>level:
                                q+=weight
                                A+=weight*(v[k]-k)
                                jump+=weight*v[k]/k
                            elif t+1==m-2*k:
                                D+=weight*(v[k]-k)
                            else:
                                nxt[j]+=weight
                    mass=nxt
                W=V[0][0][-1]
                assert W==k+A+D and q*level<=W and before<=D+jump and jump<=W/k
                hits+=int(q>0)
                beta=(1+q)/2
                assert (W+A+k*q)/2==beta*k+A+D/2
    assert hits>10
    print('96 exact finite laws, crossing cases',hits)

def other_checks():
    # Conditional and unrestricted error couplings at both ends of the range.
    for p in (Q(1,1000), Q(1,9), Q(1,2)):
        for c in (Q(0), Q(1,10), Q(1)):
            for gamma in (1,2):
                h,l = (1-c,1+c*(1/p-1)),(1,1)
                s = l if gamma==1 else tuple((a+b)/2 for a,b in zip(h,l))
                err=lambda a: sum(prob*abs(y-z)/2 for prob,y,z in zip((1-p,p),a,s))
                assert max(err(h),err(l))==c*(1-p)/gamma
                assert (1-p)*h[0]+p*h[1]==1
    assert Q(3,16)*Q(15,17)<3-2*sqrt(2)
    for i in range(251):
        a=Q(750+i,1000)
        s=sqrt(3-float(a))-1
        assert s*s>=1-float(a)-1e-14 and s*s>3/16*exp(13/15-float(a))
    assert Q(comb(16,4),comb(32,4))==Q(91,1798)
    # Predictable timing example using a Chebyshev upper bound.
    mu=Q(4999,4)
    assert Q(1,10)+mu*Q(3,4)/(mu-1000)**2 < Q(116,1000)
    assert Q(3,4)-Q(1,5000**2)>Q(7499,10000)
    print('Multi-harm gap',1-comb(16,4)/comb(32,4))
    print('Proxy errors, stationary two-factor candidate and tangent bound passed')

def check_grid(path,out):
    with path.open() as f:
        raw=list(csv.reader(f))
    assert len(raw)==1023
    with (out/'support.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['m','a','D_lower_num','D_upper_num','denominator'])
        for expect,row in enumerate(raw,2):
            m,*b=map(int,row)
            assert m==expect and len(b)==4
            for i,a in enumerate((Q(3,4),Q(1))):
                l,h=b[2*i:2*i+2]
                denom=m*2000000
                offset=int((1-a)*2000000)
                t=(sqrt(3-float(a))-1)**2
                assert 0<=l<=h and (l+offset)/denom<=t+(1-float(a))/m+1e-12
                assert (h+offset)/denom>=t-float(a)/m-1e-12
                if i==0:
                    assert l+offset==h+offset==denom//4
                else:
                    # Integer comparison to (3-2 sqrt(2))*(m-2)/m.
                    u=(m-2)*2000000
                    assert (3*u-l)**2 >= 8*u*u >= (3*u-h)**2 and h<=3*u
                if m in (2,3,5,10,16,32,50,100,256,512,1000,1024):
                    w.writerow([m,str(a),l+offset,h+offset,denom])
                    if m in (50,1000):
                        print('support',m,a,(l+offset)/denom,(h+offset)/denom)
    print('Directed checks of 2,046 finite support values passed.')

if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True,parents=True)
    linked(out)
    stopping_test()
    other_checks()
    if len(sys.argv)>2:
        check_grid(Path(sys.argv[2]),out)
