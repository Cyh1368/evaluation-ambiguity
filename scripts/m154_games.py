#!/usr/bin/env python3
"""Finite falsification checks for M150 and M151, CPU only.

Solve two *different* LPs on explicit public trees, using the HiGHS primal
optimum only as a source of rational candidates. Check all inequalities and
the matching objectives exactly. Also check small limiting price examples.
"""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import argparse
import csv
from pathlib import Path

from scipy.optimize import linprog
from scipy.sparse import coo_matrix


class LP:
    def __init__(self):
        self.vars = {}
        self.le, self.eq = [], []

    def row(self,terms,rhs=0,eq=False):
        d = {}
        for name,c in terms:
            self.vars.setdefault(name,len(self.vars))
            d[name]=d.get(name,0)+c
        (self.eq if eq else self.le).append((d,rhs))

    def solve(self,obj, *, with_solution=False):
        def as_matrix(rows):
            if not rows:
                return None,None
            triples=[(i,self.vars[t],float(c)) for i,(d,_) in enumerate(rows) for t,c in d.items()]
            i,j,w=zip(*triples)
            return coo_matrix((w,(i,j)),shape=(len(rows),len(self.vars))),[float(b) for _,b in rows]
        A,b=as_matrix(self.le)
        M,y=as_matrix(self.eq)
        sol=linprog([float(obj.get(t,0)) for t in self.vars],A,b,M,y,method="highs")
        assert sol.success
        # Recover the basic solution by exact sparse elimination on the
        # suggested active constraints. The resulting solution still has
        # to satisfy every inequality and match the opposing objective.
        cand={t:float(sol.x[j]) for t,j in self.vars.items()}
        vv={t:Q(0) for t,v in cand.items() if abs(v)<1e-10}
        index=self.vars
        basis={}
        for terms,rhs in self.eq+self.le:
            if abs(sum(float(a)*cand[t] for t,a in terms.items())-float(rhs))>1e-9:
                continue
            row={t:Q(a) for t,a in terms.items() if t not in vv and a}
            rhs=Q(rhs)
            while row:
                key=min(row,key=index.get)
                a=row.pop(key)
                if key not in basis:
                    basis[key]=({k:b/a for k,b in row.items()},rhs/a)
                    break
                terms2,rhs2=basis[key]
                rhs-=a*rhs2
                for t,b in terms2.items():
                    row[t]=row.get(t,0)-a*b
                    if not row[t]:
                        del row[t]
        assert len(vv)+len(basis)==len(index)
        for t in sorted(basis,key=index.get,reverse=True):
            row,rhs=basis[t]
            vv[t]=rhs-sum(a*vv[k] for k,a in row.items())
        assert min(vv.values()) >= 0
        for rows in (self.eq,self.le):
            for d,b in rows:
                val=sum(vv[t]*a for t,a in d.items())
                assert val<=b and (rows is self.le or val==b),(val,b,d)
        objective=sum(c*vv[t] for t,c in obj.items())
        return (objective,vv) if with_solution else objective


def tree(m,advance):
    # At each time the score is 1 on a weak job, otherwise 0 or 4.
    # The next type is disclosed in advance exactly in the low game.
    # Merge identical public histories. A score always reveals today's type.
    laws = {0: Q(3,8),1: Q(1,2),4: Q(1,8)}
    nodes={():Q(1)}
    children={}
    marginal={}
    for word in product(laws,repeat=m):
        p=Q(1)
        for v in word:
            p*=laws[v]
        seq=tuple((v, int(word[i+1]==1) if advance and i+1<m else -1)
                  for i,v in enumerate(word))
        for i in range(1,m+1):
            h=seq[:i]
            nodes[h]=nodes.get(h,0)+p
        marginal[word]=p
    for h in nodes:
        if h:
            children.setdefault(h[:-1],[]).append(h)
    for h,cc in children.items():
        assert sum(nodes[x] for x in cc)==nodes[h]
        assert sum(nodes[x]*x[-1][0] for x in cc)==nodes[h]
    return nodes,children,marginal


def game(m,advance,k,order):
    weights,children,_=tree(m,advance)
    leaves=[h for h in weights if len(h)==m]
    terms=lambda h:[(x,weights[x]/weights[h],x[-1][0]) for x in children[h]]
    # First maximize security using the recursion for red's stopping
    # decision. x represents private randomized fractional audit choices.
    blue=LP()
    for h in weights:
        if h:
            blue.row([(("x",h),1)],1)
    for h in leaves:
        blue.row([(("x",h[:t]),1) for t in range(1,m+1)],k)
    if order=="adaptive":
        for h in children:
            blue.row([(("v",h),1)]+[(("x",x),-p*z) for x,p,z in terms(h)])
            if len(h)<m-1:
                blue.row([(("v",h),1)]+[(("v",x),-p) for x,p,z in terms(h)])
    elif order=="committed":
        for t in range(1,m+1):
            blue.row([(("v",()),1)]+[(("x",h),-p*h[-1][0])
                                        for h,p in weights.items() if len(h)==t])
    else:
        blue.row([(("v",()),1)]+[(("x",h),-p*h[-1][0]/m)
                                    for h,p in weights.items() if h])
    v=-blue.solve({("v",()):-1})

    # Then minimize over red's time weights and a martingale certificate for
    # every possible blue policy. Weight units here sum to 1, not m.
    red=LP()
    obj={("z",()):k}
    q=lambda h:("q",h if order=="adaptive" else len(h))
    for h in leaves:
        red.row([(q(h[:i]),1) for i in range(m)],1,True)
    for h in children:
        red.row([(("z",h),1)]+[(("z",x),-p) for x,p,z in terms(h)],0,True)
        if order=="uniform":
            red.row([(q(h),m)],1,True)
        for x,p,z in terms(h):
            red.row([(q(h),z),(("z",x),-1),(("e",x),-1)])
            obj["e",x]=weights[x]
    upper=red.solve(obj)
    assert v==upper and Q(k,m)<=v<=1,(m,k,advance,order,v,upper)
    return v


def pathwise(prices,weights,r):
    remaining=Q(1)
    score=Q(0)
    residual=Q(0)
    for u,w in sorted(zip(prices,weights),reverse=True):
        effort=min(remaining,w/max(r,u))
        score+=u*effort
        remaining-=effort
        residual+=w*max(0,1-u/r)
    pts=set(prices)|{Q(0),Q(1)}
    dual=min(a+sum(w*max(0,u-a)/max(r,u) for u,w in zip(prices,weights))
             for a in pts if a<=1)
    assert score==dual
    return score,residual


def grid(grid,weights,r,c):
    # At a node an extreme continuation on the grid needs at most two
    # prices bracketing the current one. The law can depend on the past.
    @lru_cache(None)
    def value(path):
        if len(path)==len(weights):
            score,res=pathwise(path,weights,r)
            return score-(c-1)*res
        u=path[-1]
        best=value(path+(u,))
        for a in grid:
            if a>=u:
                break
            for b in reversed(grid):
                if b<=u:
                    break
                y=((b-u)*value(path+(a,))+(u-a)*value(path+(b,)))/(b-a)
                best=max(best,y)
        return best
    return max(value((x,))-c*x for x in grid)


def main(out):
    rows=[]
    for m in (2,3,4):
        assert tree(m,False)[2]==tree(m,True)[2]
        for k in range(1,m+1):
            answers={}
            for hint in (False,True):
                vv=tuple(game(m,hint,k,mode) for mode in ("uniform","committed","adaptive"))
                assert vv[0]>=vv[1]>=vv[2]
                answers[hint]=vv
                rows.append((m,k,"one_early" if hint else "with_job",*map(str,vv)))
            # Advance type disclosure has no value to blue against a
            # committed launch when all positives are identical? Do NOT
            # impose equality. More blue information is weakly better.
            assert answers[True][0]>=answers[False][0]
            assert answers[True][1]>=answers[False][1]
            if k==1:
                print("m",m,"k",k,"uniform, committed, adaptive",*[tuple(map(str,a)) for a in answers.values()])
    assert any(x[2]=="one_early" and Q(x[-1])<Q(y[-1])
               for x in rows for y in rows if x[:2]==y[:2] and y[2]=="with_job")
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("w",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(("m","k","announcement","uniform","committed","adaptive"))
        writer.writerows(rows)
    print("PASS",len(rows)*3,"game values with rational lower and upper certificates")
    prices=tuple(Q(i,10) for i in range(11))
    value=grid(prices,(Q(3,10),Q(7,10)),Q(1,50),1)
    assert value>=Q(6,35)
    print("Two-price-date additive grid lower",value)
    for r in (Q(1,50),Q(1,4),Q(3,4)):
        for c in (1,2):
            value=grid(prices,(Q(1,4),Q(1,4),Q(1,2)),r,c)
            assert value<=Q(233,1000)
            print("Three-price-date lower r",r,"c",c, value)
    print("PASS small price-grid primal and dual objectives")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("data/m154/games.csv"))
    main(p.parse_args().out)
