"""Separate-test exact optimization using rational-slope cuts; see exact.md."""
from fractions import Fraction as Q
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]


def hull(lines, start=0):
    """Drop lines never needed on b >= start. Entries mean intercept - slope*b."""
    keep, starts = [], []
    for s in sorted(lines, reverse=True):
        while keep:
            t = keep[-1]
            x = (lines[t] - lines[s]) / (t - s)
            if x > starts[-1]:
                break
            keep.pop()
            starts.pop()
        starts.append(x if keep else start)
        keep.append(s)
    return keep, starts


def envelope(lines):
    return {s: lines[s] for s in hull(lines)[0]}


def crossing_pairs(lines,h,v):
    from bisect import bisect_right
    if not h:
        return
    s1, b1=hull(lines)
    s2, b2=hull({1/j:(lines[j]+h[j])/j for j in h},float('-inf'))
    for index,s in enumerate(s1):
        upper=lines[s]-s*b1[index]+v
        lower=lines[s]-s*b1[index+1]+v if index+1<len(b1) else upper
        assert index+1<len(b1) or s==0
        for i in range(bisect_right(b2,lower)-1,bisect_right(b2,upper)):
            yield s,1/s2[i]


def verify_step(before,after,c,us,vs):
    """Direct per-tag policy inequality at knots. Interpolate policies between knots."""
    from bisect import bisect_right
    slopes,starts=hull(before)
    def continuation(b):
        assert b>=0
        s=slopes[bisect_right(starts,b)-1]
        return before[s]-s*b
    target,knots=hull(after)
    assert target[-1]==0
    for t,b in zip(target,knots):
        loss=after[t]-t*b
        a=loss-continuation(b)-max(vs)
        for u,v in zip(us,vs):
            y=max(0,u-a)
            assert y<=min(c,b)
            assert a+v+continuation(b-y)<=loss


def solve(m, k, fast=False):
    sys.path.insert(0, str(ROOT / 'scripts'))
    from m153_labels import alphabet, free
    from m154_games import LP
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    tags = alphabet(m,k,'separate')[::-1]
    lp = LP()
    rows = set()
    hs = set()

    def add(desc):
        if desc in rows:
            return
        rows.add(desc)
        typ, n, s, j = desc
        if typ == 'root':
            lp.row(free(('d',m,s))+free(('w',m,k))+[('c',-k*s)])
            return
        rhs = free(('d',n-1,s))+free(('v',n))
        if typ == 'shift':
            rhs += free(('u',n))
            if j==0:
                rhs += [('c',-1)]
            t = s+j
        else:
            rhs = [(name, (j-1)*coef/j) for name,coef in rhs]
            rhs += free(('d',n-1,j),1/j)+free(('h',n,j),1/j)
            t = 1+s*(j-1)/j
            for count,bit in ([] if (n,j) in hs else tags[n-1]):
                lp.row(free(('q',n,count),1-j)+free(('w',n-1,count-bit))
                       +free(('w',n,count),-1)+free(('h',n,j),-1),-j*bit)
                # all mixed lines reuse this h variable
            hs.add((n,j))
        lp.row(rhs + free(('d',n,t),-1))

    lp.row(free(('d',0,Q(0))), eq=True)
    for n,level in enumerate(tags,1):
        for count,bit in level:
            if n==1:
                lp.row(free(('w',0,count-bit)),eq=True)
            lp.row(free(('q',n,count),-1)+free(('u',n),-1),-bit)
            lp.row(free(('q',n,count))+free(('w',n-1,count-bit))
                   +free(('w',n,count),-1)+free(('v',n),-1))
        for s in map(Q,range(n)):
            for j in (0,1):
                add(('shift',n,s,j))
            for j in range(1,n):
                if j==1 or s%j==0:
                    add(('mix',n,s,Q(j)))
    for s in map(Q,range(m+1)):
        add(('root',m,s,0))

    def oracle(sol):
        def read(name):
            return sol.get((name,'+'),0)-sol.get((name,'-'),0)
        c=sol['c']
        lines = {Q(0):Q(0)}
        cuts=[]
        for n,level in enumerate(tags,1):
            us = [i-read(('q',n,l)) for l,i in level]
            vs = [read(('q',n,l))+read(('w',n-1,l-i))-read(('w',n,l)) for l,i in level]
            u,v=max(us),max(vs)
            h={j:max(a*j+b for a,b in zip(us,vs)) for j in lines if j>=1}
            new, which = {}, {}
            def propose(t,value,desc):
                if t not in new or new[t] < value:
                    new[t]=value
                    which[t]=desc
            for s,value in lines.items():
                propose(s,value+v+u-c,('shift',n,s,0))
                propose(s+1,value+v+u,('shift',n,s,1))
            pairs=crossing_pairs(lines,h,v) if fast else ((s,j) for s in lines for j in h)
            for s,j in pairs:
                propose(1+s*(j-1)/j,((j-1)*(lines[s]+v)+lines[j]+h[j])/j,('mix',n,s,j))
            before=lines
            lines=envelope(new)
            if isinstance(c,Q):
                verify_step(before,lines,c,us,vs)
            if fast:
                cuts.append({s:which[s] for s in lines})
            else:
                cuts.extend(which[s] for s in lines)
        if fast:
            active={max(lines,key=lambda s:lines[s]-s*c*k*x)
                    for x in [Q(1),Q(99,100),Q(101,100)]}
            needed=[('root',m,s,0) for s in sorted(active)]
            for level in reversed(cuts):
                prev=set()
                for t in sorted(active):
                    row=level[t]
                    needed.append(row)
                    prev.add(row[2])
                    if row[0]=='mix':
                        prev.add(row[3])
                active=prev
            cuts=needed
        else:
            cuts.extend(('root',m,s,0) for s in lines)
        return max(z-s*c*k for s,z in lines.items())+read(('w',m,k)),cuts

    def approximate():
        def matrix(block):
            r, col, data=zip(*[(i,lp.vars[t],float(x)) for i,(row,b) in enumerate(block)
                            for t,x in row.items() if x])
            return coo_matrix((data,(r,col)),shape=(len(block),len(lp.vars))),[float(b) for _,b in block]
        sol=linprog([int(t=='c') for t in lp.vars], *matrix(lp.le),*matrix(lp.eq),method='highs')
        assert sol.success, sol.message
        return {t:float(sol.x[i]) for t,i in lp.vars.items()},sol

    def certify_lower():
        # Nonnegative multipliers on <= rows, free multipliers on equations.
        # If their variable coefficients sum to >= -objective and dual
        # RHS sums to -c*, then every nonnegative primal vector costs >= c*.
        dual = LP()
        obj = {}
        columns = {t:[] for t in lp.vars}
        for kind,block in [('eq',lp.eq),('le',lp.le)]:
            for index,(row,b) in enumerate(block):
                for sign in ((1,-1) if kind=='eq' else (1,)):
                    name = (kind,index,sign)
                    obj[name]=sign*b
                    for t,coeff in row.items():
                        columns[t].append((name,-sign*coeff))
        for t,column in columns.items():
            dual.row(column,int(t=='c'))
        return -dual.solve(obj)

    for step in range(500):
        cand,numeric=approximate()
        gap,cuts=oracle(cand)
        if gap<1e-8:
            if fast:
                sys.path.insert(0,str(Path(__file__).parent))
                from sparse import verify
                sol=verify(lp,numeric)
                c=sol['c']
            else:
                c,sol=lp.solve({'c':1},with_solution=True)
            gap,cuts=oracle(sol)
            if gap==0:
                if not fast:
                    assert certify_lower()==c
                return c,step,len(rows)
        prev=len(rows)
        for desc in cuts:
            add(desc)
        assert len(rows)>prev, (step,gap)
    raise ValueError('row generation did not converge')


EXACT = {
    (6,2):Q(1627,1246),
    (6,3):Q(43,34),
    (8,1):Q(188637,95813),
    (8,2):Q(8010731,5542836),
    (8,4):Q(1298,1013),
    (9,3):Q(1135772,868071),
    (10,1):Q(218041546,100932429),
    (10,2):Q(107998871014669771,68559279085419766),
    (12,3):Q(23683750072316143955418850294068022442340249891517344034009,
             16586600176210585000690436065555107208027900293647408212074),
    (12,4):Q(40579968280949564631034345255152599,
             30778689017557469630851175405940682),
    (16,1):Q(45577980786904248065658985979378341621370411179532389,
             17315613127787752407287266320470747164712757372901131),
    (16,2):Q(40041340553827113636838245964999072414289292174801637435070978208853602894304447368312518916219665590382886626783026197004794377781881127355403868584728458186769969241008634918722170758897731349095176591823203074928707004236988389415370632738260147764811902740406853115101740695858517562006533703341951845862024824660433962716157352827,
             21142622015189586656400481008845623222037130260197173664412920124721285018086057228451635403991536868065705063303142674939950300287320113387482775293922770267415314033281108317122364919010240110550887497024219236635252171415731819405852402801114842175446944557731578900445587940082970085486287845830644231292537656131873952760422181144),
}


def _sqrt(value,up=False):
    from math import isqrt
    d=10**100
    n=isqrt(int(value*d*d))
    return Q(n+int(up),d)


def diffuse(m,k,beta):
    """Clean-cap witness. Spread high clean wins over paths in the low law."""
    best=Q(1)
    for j in range(12,41):
        M=max(Q(1),Q(m*j,20*k))
        mu=m/M
        hits=((m-1)*beta/((1-beta)*M)).__ceil__()
        var=mu*(1-1/M)
        high=(mu+k-_sqrt(var+(mu-k)**2,True))/2
        best=max(best,M*high/(k+(M-1)*min(k,hits)))
    return best


def rare(m,k):
    """Rotate ordinary trials with one slot permanently reserved for rare wins."""
    if k<2 or m>1000 or m>6*k:
        return Q(1)
    best=Q(1)
    d=10**16
    for a in sorted(set([Q(k-1,m)]+[Q(j,20) for j in range(8,19)])):
        n=int(d*a)
        for shift in (-1,0,1):
            p=min(Q(1),Q(k+shift,m*a))
            f=[0]+[d]*(k-1)
            gain=0
            u,v=p.numerator,p.denominator
            for _ in range(m):
                gain+=d-n+min(n,f[-1])
                f=[0]+[y-((min(y,n)-min(x,n))*u+v-1)//v
                       for x,y in zip(f,f[1:])]
            best=max(best,gain/(n*k/p+(d-n)*m))
    return best


def single(m,k,beta):
    """Additional lower, upper and exact label. Combine with the old interval."""
    if beta==1 and (m,k) in EXACT:
        c=EXACT[m,k]
        return c,c,str(c)
    if beta==1:
        return rare(m,k),Q(m,k),''
    delta=Q(k,m)
    pilot=min(Q(k),1/beta)
    upper=1/(beta*delta)
    for e in [Q(j,100) for j in range(1,100)]+[Q(1,2**j) for j in range(7,130,2)]:
        eta=delta*(1-e)
        alpha=min(Q(1),2*_sqrt(eta))
        if alpha:
            upper=min(upper,pilot+1/alpha+1/(2*m*eta*e))
    return diffuse(m,k,beta),upper,''


if __name__=='__main__':
    for m,k in [(2,1),(3,1),(4,2),(5,2),*EXACT]:
        result,steps,rows=solve(m,k,m>10)
        print(m,k,result,steps,rows,flush=True)
        if (m,k) in EXACT:
            assert result==EXACT[m,k]
