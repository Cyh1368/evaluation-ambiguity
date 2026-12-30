"""Directed chain bounds and independent longer-horizon tests, no random draws."""
import csv
from decimal import Decimal as D, getcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
getcontext().prec=70
out=Path('data/processed/evaluation-ambiguity-review')
old=Path('data/processed/sharp-asymptotics')
def write(name, rows):
    with open(out/('linked_'+name+'.csv'),'w') as h:
        w=csv.DictWriter(h,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def ticks(x,upper=False):
    return x.quantize(D('1e-10'),rounding=ROUND_CEILING if upper else ROUND_FLOOR)
def chain(p,N,u):
    s=f=p
    A=scale-p
    for i in range(1,N):
        f=(s*f+u)//scale
        s+=f
        if s>scale:
            return s,0,0
        A+=scale-s
    return s,f,A
scale=10**50
def certify(N):
    a,b=0,scale
    for _ in range(90):
        p=(a+b)//2
        if chain(p,N,scale-1)[0]<=scale:
            a=p
        else:
            b=p
    s,F,A=chain(a,N,0)
    S,g,B=chain(a,N,scale-1)
    assert 0<s<=S<=scale and 0<F<=g<=scale and 0<=B<=A
    loglo=D(B)/scale+(D(F)/scale).ln()
    loghi=D(A)/scale+(D(g)/scale).ln()
    M=N
    tail=D(4)/M+(M+2)*D(g)/scale
    tangent=D(scale-s)/s*D(A)/scale
    return dict(N=N,p_ticks=a,s_lo=s,s_hi=S,f_lo=F,f_hi=g,a_lo=B,a_hi=A,
                tail=ticks(tail,True),tangent=ticks(tangent,True),
                C_lo=ticks(loglo-tail-D('1e-50')),C_hi=ticks(loghi+tangent+D('1e-50'),True))
cert=[certify(n) for n in [128,2048,65536]]
write('constant',cert)
cl,ch=cert[-1]['C_lo'],cert[-1]['C_hi']
assert ch-cl<D('0.0003')
print('linked C',cl,ch)
def inv(z):
    a,b=D(0),max(z,D(2))
    for _ in range(120):
        t=(a+b)/2
        if t+t.ln()<z:
            a=t
        else:
            b=t
    return a-D('1e-25'),b+D('1e-25')
def crude(x):
    return 2+inv((x-2).ln()-1)[1]
def octave(x):
    # A.3 witness, choose highest feasible initial price for each octave count.
    v=D(0)
    total=D(0)
    for j in range(1,200):
        c=(x-1)/(100*2**j)
        if c<1:
            break
        N=int(D(2**j).sqrt().to_integral_value(rounding=ROUND_CEILING))
        total+=N*(1-(-D(2).ln()/N).exp())*(1-D(-j-1).exp())
        v=max(v,(1+c*total)/(1+c))
    return max(v,D(1))
def row(m,k,beta,lo,hi,method):
    L=(D(m)/k).ln()
    two=L-L.ln()
    assert lo<=hi
    return dict(m=m,k=k,beta=beta,method=method,lo=ticks(lo),hi=ticks(hi,True),
                residual_lo=ticks(lo-two-D('1e-25')),residual_hi=ticks(hi-two+D('1e-25'),True),
                leading=ticks(L),two=ticks(two),three_lo=ticks(two+cl) if k==1 else '',
                three_hi=ticks(two+ch,True) if k==1 else '')
rows=[]
for d in csv.DictReader(open(old/'linked.csv')):
    m=int(d['m'])
    if m in [2,3,5,10,16,32,50,100,256,512,1000,1024]:
        lo,hi=(D(d[key])/2000000 for key in ['lo_ticks','hi_ticks'])
        if m==2:
            lo=hi=D(1)
        if m==3:
            value=2-D(3).sqrt()/2
            lo,hi=value-D('1e-25'),value+D('1e-25')
        rows.append(row(m,1,1,lo,hi,'M217-replayed'))
        if m==1000:
            assert (lo,hi)==(D('4.1114'),D('4.11225'))
            print(rows[-1])
held={int(d['m']):(D(d['lo_ticks'])/100000,D(d['hi_ticks'])/100000)
      for d in csv.DictReader(open(out/'linked_holdout.csv'))}
assert set(held)=={2048,4096,8192,16384}
long=[]
for i in [11,12,13,14,16,18,20,24,28,32,40,48,56,64,80,96,128,160,192,224,256]:
    m=2**i
    L=D(m).ln()
    lo=inv(L+cl)[0]
    M=max(3,int(2*(lo/2).exp()))
    tail=D(4)/M+(M+2)*(-lo).exp()+D('1e-25')
    hi=min(crude(D(m)),1+inv(L+ch+tail-1)[1])
    if m in held:
        l,u=held[m]
        print('check',m,ticks(lo),ticks(hi,True),l,u)
        assert l<=hi and u>=lo
        rows.append(row(m,1,1,max(l,lo),min(u,hi),'check'))
    else:
        rows.append(row(m,1,1,lo,hi,'chain'))
    lo=inv(D(m-1).ln()+cl)[0]
    tail=D(4)/M+(M+2)*(-lo).exp()+D("1e-25")
    h=1-100*(-lo/2).exp()
    for beta in [D('.05'),D('.5')]:
        U=1+inv(L+ch+tail-1-max(beta,h).ln())[1]+D('1e-25')
        long.append(row(m,1,beta,lo,U,'cap'))
    for k in [2,100]:
        long.append(row(m*k,k,1,octave(D(m))-D('1e-25'),crude(D(m)),'octaves'))
    assert hi-lo<1 if i>=20 else True
write('intervals',rows)
write('variants',long)
print('linked grids',len(rows),len(long),rows[-1])
