"""Exact replay without search."""
import csv,json,sys,ast,io,math
from fractions import Fraction as Q
from pathlib import Path
from math import comb as C
from decimal import Decimal as D,getcontext
sys.path.insert(0,'scripts/sharp_asymptotics')
from audit_suffix import positive_log_upper as logup,check as oldcheck
from audit_clocks import audit
from audit_prefix import replay
data=Path('data/processed/evaluation-ambiguity-review')
src=data.parent/'sharp-asymptotics'
getcontext().prec=55

def lower(m,k,r,design,greedy):
    if not design:return Q(0)
    e=k-r+1
    n=m
    P=Q(C(m,r))
    value=blank=Q(0)
    p=m-sum(d[1] for d in design)
    assert p>=r
    for i,(code,w,b,f) in enumerate(design):
        a=Q(code,10**6)
        assert 0<a<=1 and (a==1)==(i==len(design)-1)
        N=[C(w,j)*C(n-w,r-j) for j in range(1,r+1)]
        y=Q(sum(j*s for j,s in enumerate(N,1)),w)
        assert y==C(n-1,r-1)
        if b:
            z=e+1-b
            assert i==0 and z+b+r-2==k and 0<z<w
            assert m-w-f>=r and f>=m-p-w and f>=b*z*(r-1)
            assert a*y<=C(f,r-1) and w*y<=P
            A=Q(w*(r-1),f)
            u,v=(A-Q(1,b))/(w-z),A/(w-z)
            marked=z*b*(r-1)
            assert 0<=u<=v<=1 and u*marked+v*(f-marked)==r-1
            assert a*(P-w*y)<=C(m-w-f,r)
            cells=[a*w*y]+[Q(0)]*(r-1)
            value+=a*z*y
        else:
            assert w>=r*(e+1)
            G=a*e*y
            delta=max(0,e*y-N[-1])
            cells=[a*v for v in N]
            cells[-1]+=a*delta
            cells[0]-=r*a*delta
            assert min(cells)>=0 and sum(cells)<=a*P
            if greedy:
                mass=a*w*y-r*G
                alloc=[]
                for j,cap in enumerate(N,1):
                    part=min(mass/j,cap-(G if j==r else 0))
                    alloc.append(part)
                    mass-=part*j
                assert mass==0 and min(alloc)>=0
                alloc[-1]+=G
                if sum(alloc)>a*P:
                    ratio=(a*P-sum(cells))/(sum(alloc)-sum(cells))
                    alloc=[q+ratio*(u-q) for q,u in zip(cells,alloc)]
                cells=alloc
            assert cells[-1]>=G
            assert sum(j*q for j,q in enumerate(cells,1))-r*G==a*(w-r*e)*y
            value+=G
        other=[s-q for s,q in zip(N,cells)]
        assert min(cells+other)>=0
        assert sum(j*q for j,q in enumerate(other,1))==(1-a)*w*y
        spare=a*P-sum(cells)
        assert spare>=0
        blank+=spare
        P=(1-a)*P-sum(other)
        assert P>=0
        n-=w
    assert P==0 and n==p and blank==C(p,r)
    return value/C(k,r)

def upper(m,k,r,c,args):
    n,t,idx,W,L=args
    W,L=Q(W),Q(L)
    j,b=int(c['j']),int(c['b'])
    d,rate=Q(c['d']),Q(c['rate'])
    e=k-r+1
    a0=d*j/(2*(j+1)*e) if j>1 else d/(2*e)
    R=Q(idx,10)
    a=a0/R
    assert k<=n<m and 1<=t<=r and a<=1
    mu=Q(t,n)
    prob=[Q(C(n,i)*C(m-n,r-i),C(m,r)) for i in range(r+1)]
    assert sum(prob)==1
    lam=Q(r,m)-sum((i-t)*prob[i] for i in range(t+1,r+1))/n
    assert 0<lam<=mu and L>=logup(mu/lam)
    E=(prob[-1]-Q(r,m)*sum(Q(e-1,e)**i for i in range(1,min(n,400)+1)))/(e*lam)
    h=max(0,a/mu-1)
    slope=(Q(j-1,j) if j>1 else 1) if h else 0
    if h:
        assert W>0 and logup(h/W)<=1+W+E-R*slope*(1+1/h)
    else:assert W==0
    return Q(C(m,r-1),C(k,r))*(2*e-1+e*(R+L+max(0,E-R*slope+W))+d*(b-j)*rate)

def rows(name):
    with (src/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def regression():
    # At n=m-1 there is always at least one remaining harm, so log(mu/lam)=0.
    cases=[]
    with (src.parent/'tightened-bounds'/'multiple.csv').open() as f:
        for d in csv.DictReader(f):
            if d['status']=='exact':
                m,k,r=(int(d[q]) for q in ('m','k','r'))
                assert m%r==0 and k-r+1>=m//r
                assert Q(d['exact'])==Q(C(m,r),C(k,r))
                cases.append((m,k,r,Q(d['exact'])))
    assert len(cases)==10
    for r in (2,3,4):
        m=100
        L=lower(m,r,r,[[1000000,80,0,0]],True)
        cases.append((m,r,r,L))
    for m,k,r,L in cases:
        bound=upper(m,k,r,dict(j=1,b=1,d=1,rate=0),[m-1,1,5*m,'0','0'])
        assert bound>=L
    for r in (2,3,4):
        for j in range(2,r+1):
            # log k=2 log 8, log x=j(j-1) log 8 at this tie.
            for change in (-1,0,1):
                loss={i:Q(j*(j-1)+change,i)+i-1 for i in range(1,r+1)}
                assert {i for i in loss if loss[i]==min(loss.values())}==({j-1} if change<0 else {j} if change else {j-1,j})
    print("10 exact PH rows, 3 no-spare cases, 18 branch comparisons passed")

def main():
    regression()
    stream=io.StringIO()
    out=csv.writer(stream,lineterminator='\n')
    out.writerow('m k r x report exact old_L old_U old_L_norm old_U_norm old_factor old_lo_id old_hi_id round1_L round1_U new_L new_U new_L_norm new_U_norm new_factor lo_id hi_id leading two_term midpoint old_closer new_closer precision search_cpu_s L_exact U_exact'.split())
    seen=set()
    designs=[json.loads(line) for line in (data/'joint-designs.jsonl').read_text().splitlines()]
    for v,o,c,s,p in zip(designs,rows('figure7'),rows('clocks'),rows('suffix'),rows('prefix')):
        m,k,r=(v[q] for q in ('m','k','r'))
        assert all(tuple(int(d[q]) for q in ('m','k','r'))==(m,k,r) for d in (o,c,s,p))
        x=m//k
        assert m==x*k and k==16 and o['report']=='PH'
        seen.add((r,x))
        e=k-r+1
        audit(c)
        oldcheck(s,c)
        if o['lower_source']=='prefix':lo=replay(m,k,r,ast.literal_eval(p['design']))
        elif m==32 and r==3:lo=Q(C(30,3),C(16,3))
        else:lo=Q(min(C(m,r),e*C(m-1,r-1)),C(k,r))
        hi=Q(s['U']) if o['upper_source']=='suffix' else Q(C(m,r),C(k,r))
        assert math.isclose(float(lo),float(o['new_L']),rel_tol=2e-15) and math.isclose(float(hi),float(o['new_U']),rel_tol=2e-15), (m,r,lo,hi,o['new_L'],o['new_U'])
        L,U=lo,hi
        li,ui=o['lower_source'],o['upper_source']
        for i in range(2):
            l=lower(m,k,r,v['lower'][i],i==1)
            u=upper(m,k,r,c,v['upper'][i])
            if l>L:L,li=l,'J'+str(i+1)
            if u<U:U,ui=u,'T'+str(i+1)
            if i==0:l1,u1=L,U
        assert L<=U and (not o['exact'] or L==U==Q(o['exact']))
        scale=x**(r-1)
        G=Q(e*C(m,r-1),C(k,r))
        logx=D(x).ln()
        Y=min(logx/j+(j-1)*D(k).ln()/2 for j in range(1,r+1))
        lead=D(e*k**(r-1))*logx/(math.perm(k,r))
        second=D(G.numerator)/G.denominator*(Y-(1+Y-logx/r).ln())/scale
        mid=(lead+second)/2
        def which(l,u):
            guard=Q(1,10**40)
            if u/scale<Q(mid)-guard:return 'leading' if lead<second else 'two_term'
            if l/scale>Q(mid)+guard:return 'leading' if lead>second else 'two_term'
            return 'open'
        out.writerow([m,k,r,x,'PH',o['exact'],*map(float,[lo,hi,lo/scale,hi/scale,hi/lo]),o['lower_source'],o['upper_source'],*map(float,[l1,u1,L,U,L/scale,U/scale,U/L]),li,ui,float(lead),float(second),float(mid),which(lo,hi),which(L,U),'Q + Decimal55',v['seconds'],str(L),str(U)])
        print(r,x,float(L/scale),float(U/scale),float(U/L),which(L,U))
    assert seen=={(r,x) for r in [2,3,4] for x in [2,4,10,50,256,1000,16384,100000,1000000]} and len(designs)==27
    path=data/'joint.csv'
    if '--write' in sys.argv:path.write_text(stream.getvalue())
    assert path.read_text()==stream.getvalue()
if __name__=='__main__':main()
