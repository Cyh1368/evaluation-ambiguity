"""Reconstruct the two finite panels by key and check their TeX coordinates."""
import csv
from fractions import Fraction as Q
from math import log, sqrt, isclose
from pathlib import Path
import re
import sys
sys.path[:0]=['scripts/sharp_asymptotics','scripts/tightened_bounds']
import exact, rare, separate, b_upper

data=Path('data/processed')
S=data/'sharp-asymptotics'
T=data/'tightened-bounds'
J=data/'evaluation-ambiguity-review'
M=data/'multiple-harms/m153-tables'
def rows(path):
    with path.open() as f: return list(csv.DictReader(f))
def close(a,b):
    assert isclose(float(a),float(b),rel_tol=1e-13,abs_tol=1e-13),(a,b)
def rotation(m,k):
    n=int(10**7/sqrt(m/k))
    D=10**18
    mass=k*10**7*D//(m*n)
    f=[0]+[D]*k
    gain=0
    for _ in range(m):
        gain+=min(f[k],mass)
        f=[0]+[f[j]-((min(f[j],mass)-min(f[j-1],mass))*n+10**7-1)//10**7
               for j in range(1,k+1)]
    return Q(gain*n,k*(D*n+mass*(10**7-n)))

def endpoints():
    plot={}
    price={}
    for row in rows(T/'prices.csv'):
        m,k,g,a,p,i,h,u,v,s=map(int,row.values())
        val=Q(g,a)*(1+Q(max(0,s),k*u))
        price[m,k]=min(price.get((m,k),m),val)
    rot={}
    for row in rows(T/'rotate.csv'):
        m,k,d,p,n,g=map(int,row.values())
        rot[m]=max(rot.get(m,1),Q(g*p,k*(p*d+n*(10**6-p))))
    anchor=rows(M/'finite-prices.csv')
    for idx,limit in [(3,Q('0.25370')),(5,Q('3.8194'))]:
        m,k,g,a,p,i,h,u,v,s=map(int,anchor[idx].values())
        if idx==3: assert Q(s,m*u)<=limit and a==g
        else: assert Q(g,a)*(1+Q(s,k*u))<=limit
    law=rows(M/'finite-laws.csv')
    assert Q(law[0]['gap_lower'])>=Q('.25207') and Q(law[1]['ratio_lower'])>=Q('3.812')
    grid={int(d['m']):[Q(int(d[t]),2000000) for t in ['lo_ticks','hi_ticks']] for d in rows(S/'linked.csv')}
    ladder={int(d['m']):Q(d['lower']) for d in rows(S/'win.csv')}
    for row in rows(S/'figure6.csv'):
        m,k=int(row['m']),int(row['k'])
        arm=row['report']
        if arm=='A':
            if k==1 and m<=16:
                lo=hi=exact.solve(m,1,m>10)[0]
                assert lo==Q(row['exact'])
            elif m==5000:
                lo,hi=Q('3.812'),Q('3.8194')
            else:
                if k==1: lo=separate.bounds(m,1)[0]
                elif m in (200,300): lo=exact.rare(m,k)
                elif m==500: lo=rotation(m,k)
                else: lo=rot[m]
                hi=price[m,k]
                if m in (200,300): hi=min(hi,b_upper.bounds(m,k)[0])
        elif k==1:
            lo,hi=grid[m]
            if m in (2,3):
                val=1 if m==2 else 2-sqrt(3)/2
                assert lo<=val<=hi
                lo=hi=val
        else:
            lo=max(ladder[m],rare.lower(m,k))
            hi=min(plot['A',m,k][1],b_upper.bounds(m,k)[1])
        close(row['new_L'],lo)
        close(row['new_U'],hi)
        assert lo<=hi
        x=m/k
        pred=(x/(2*sqrt(x)-1)+3*log(m*k)/(32*k) if arm=='A' else log(x)-log(log(x)))
        close(row['refined'],pred)
        plot[arm,m,k]=(float(lo),float(hi),pred)
        if x==50: print('x=50',arm,k,float(lo),float(hi))
    assert len(plot)==44
    assert sqrt(50)/2 < log(50)
    for k in (1,100):
        assert plot['A',50*k,k][0]>plot['B',50*k,k][1]
        assert plot['A',50*k,k][2]>plot['B',50*k,k][2]
    for r in rows(J/'linked_intervals.csv'):
        lo,hi,twice,thirdlo,thirdhi=(Q(r[t]) for t in ('lo','hi','two','three_lo','three_hi'))
        if r['m']=='1024': assert 2*lo>twice+thirdhi
        if r['m']=='2048': assert 2*hi<twice+thirdlo
    decision=rows(data/'m221'/'decision.csv')
    art=Path('figures/budget.tex').read_text()
    for i,s in enumerate(['70.00','83.57']):
        r=decision[3*i+2]
        assert r['k']=='100'
        for t in ('lower_num','upper_num'):
            assert abs(Q(int(r[t]),int(r['denominator']))*100-Q(s))<Q(1,200)
        # S1 reports the same budget endpoints to six decimal places.
        vals=[]
        for j in (2,0,1):
            row=decision[3*i+j]
            a,b=[format(int(row[v])/int(row['denominator']),'.6f').lstrip('0') for v in ('lower_num','upper_num')]
            assert a==b
            vals.append(a)
        assert ' & '.join([vals[0],decision[3*i+1]['k'],vals[1],vals[2]]) in art
    return plot

def marks(line,x,ys,tol=.022):
    coords=[tuple(map(float,z)) for z in re.findall(r'\((\d+(?:\.\d+)?),(\d+(?:\.\d+)?)\)',line)]
    if line.startswith(r'\node'):
        # A short interval is encoded by a midpoint rather than by endpoints.
        assert abs(ys[1]-ys[0])<=4.22
        ys=[sum(ys)/2]
    assert len(coords)>=len(ys),line
    assert all(abs(u-x)<.015 for u,v in coords[:len(ys)]),(line,x)
    assert max(abs(y-t) for y,t in zip(sorted(ys),sorted(v for u,v in coords[:len(ys)])))<tol,(line,ys)
def plots(plot):
    p=Path('figures/scaling.tex').read_text().splitlines()
    labels=[i for i,t in enumerate(p) if t.startswith('% x=')]
    assert len(labels)==44
    residual=[t for t in p if (t.startswith(r'\node[exact,fill=') or
                       re.match(r'\\draw\[(?:sea|mytheorem),line width=1.15pt\]',t)) and
                       re.search(r'\([0-9.]+,(?:1[78-9]|2[0-6])\d\.',t)]
    assert len(residual)==44,len(residual)
    for j,i in enumerate(labels):
        x,k,v1,v2=re.fullmatch(r'% x=(\d+), k=(\d+), plotted endpoints ([\d.]+), ([\d.]+)',p[i]).groups()
        x,k=int(x),int(k)
        arm='A' if j<22 else 'B'
        lo,hi,pred=plot[arm,x*k,k]
        assert abs(lo-float(v1))<5.1e-6 and abs(hi-float(v2))<5.1e-6
        a=arm=='A'
        xx=(24 if a else 251)+190*log(x/2)/log(500)+(-2.5 if k==1 else 2.5)
        scale=25 if a else 10
        marks(p[i+1],xx,[151-128*log(2*v)/log(2*scale) for v in (lo,hi)],.075)
        marks(residual[j],xx,[(240 if a else 200)-(110 if a else 60)*(v-pred) for v in (lo,hi)])
    bottom=[t for t in p[p.index('% M218 linked_intervals.csv, k=1, beta=1'):] if
            t.startswith((r'\node[exact,fill=',r'\draw[mytheorem,thick]'))]
    entries=[r for r in rows(J/'linked_intervals.csv') if int(r['m'])>=1024]
    assert len(entries)==len(bottom)==22
    for row,line in zip(entries,bottom):
        xx=36+394*log(log(int(row['m']),2)/10)/log(25.6)
        marks(line,xx,[339+86*(-.8-float(row[t]))/1.1 for t in ('residual_lo','residual_hi')])
    p=Path('figures/correction.tex').read_text().splitlines()
    joint={(int(d['r']),int(d['x'])):d for d in rows(J/'joint.csv')}
    assert sum(d['new_closer']=='two_term' for d in joint.values())==7
    assert sum(d['new_closer']=='open' for d in joint.values())==20
    labels=[i for i,t in enumerate(p) if t.startswith('% x=')]
    assert len(labels)==27
    for j,i in enumerate(labels):
        x=int(p[i].split('=')[1].split(',')[0])
        r=2+j//9
        row=joint[r,x]
        xx=23+(r-2)*151+121*log(x/2)/log(500000)
        ys=[126-103*log(2*float(row[t]))/log(90) for t in ('new_L_norm','new_U_norm')]
        marks(p[i+1],xx,ys)
        assert ('mytheorem' in p[i+1])==(row['new_closer']=='two_term')
    print('Verified 44 intervals, 44 residuals, 22 long horizons and 27 complete-correction marks.')
if __name__=='__main__':
    plots(endpoints())
