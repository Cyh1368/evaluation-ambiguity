#!/usr/bin/env python3
"""M153G. Solve finite worst-case comparison in two different ways.
A tag-flow LP constructs near-extremal likelihoods. A policy and transfer-price
LP proves the upper bound. Floating point only proposes bases. Every primal
constraint, every dual constraint and equality of the objectives are checked
with fractions. The all-atom smoothing step is also verified exactly.
"""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from m154_games import LP


def alphabet(m,k,kind):
    # High-value policy fills all available slots on every path.
    if kind=="mean":
        return [[(-1,0),(-1,1)] for _ in range(m)]
    return [[(j,i) for j in range(max(0,k-t),min(k,m-t)+1)
             for i in [0,1] if 0<=j-i<=m-1-t] for t in range(m)]


def make_tree(m,k,kind):
    tags=alphabet(m,k,kind)
    levels=[[()]]
    children={}
    for a in tags:
        for h in levels[-1]:
            children[h]=[h+(x,) for x in a]
        levels.append([x for h in levels[-1] for x in children[h]])
    return tags,levels,children


def low_score(m,k,levels,children,amount):
    # Unnormalized Bellman values in likelihood-mass units.
    val={}
    for nodes in reversed(levels[1:]):
        for h in nodes:
            val[h]=[Q(0)]
            for j in range(1,k+1):
                wait=sum(val[g][j] for g in children.get(h,[]))
                spend=amount[h]+sum(val[g][j-1] for g in children.get(h,[]))
                val[h].append(max(wait,spend))
    return sum(val[h][k] for h in levels[1])


def check_witness(m,k,kind,levels,children,sol,ratio,opt):
    normalizer=sol["p",()]
    assert normalizer>0
    # Product over separate times of the high policy's one-time labels.
    # The high policy selects a uniform k-subset, or iid Bernoulli(k/(2m)).
    prev={k:Q(1)}
    seed={():Q(1)}
    for t,level in enumerate(levels[1:]):
        probs={}
        nxt={}
        for j,i in set(h[-1] for h in level):
            if kind=="mean":
                p=Q(k,2*m)
                probs[j,i]=(p if i else 1-p)
            else:
                p=Q(j,m-t)
                probs[j,i]=prev[j]*(p if i else 1-p)
                nxt[j-i]=nxt.get(j-i,0)+probs[j,i]
        prev=nxt
        for h in level:
            seed[h]=seed[h[:-1]]*probs[h[-1]]
    assert min(seed.values())>0
    eps=Q(1,10**7)
    prob={():Q(1)}
    amount={}
    for h in seed:
        if h:
            prob[h]=(1-eps)*sol["p",h]/normalizer+eps*seed[h]
            amount[h]=(1-eps)*sol["x",h]/normalizer+eps*seed[h]
    for h,cc in children.items():
        assert sum(prob[g] for g in cc)==prob[h]==sum(amount[g] for g in cc)
    # Reconstruct the high observer's exogenous chain and test each
    # conditional mean. No path follows more than k issued audit labels.
    if kind=="separate":
        weights={k:Q(1)}
        for level in levels[1:]:
            nxt={}
            for j,w in weights.items():
                cc=[h for h in level if h[-1][0]==j]
                assert sum(prob[h] for h in cc)==w==sum(amount[h] for h in cc)
                for h in cc:
                    a=j-h[-1][1]
                    assert 0<=a<=k
                    nxt[a]=nxt.get(a,0)+prob[h]
            assert sum(nxt.values())==1
            weights=nxt
        assert weights=={0:Q(1)}
    else:
        assert sum(prob[h] for h in amount if h[-1][1])<=k
    high=sum(amount[h] for h in amount if h[-1][1])
    low=low_score(m,k,levels,children,amount)
    assert k<=low<=m
    value=high/low if ratio else (high-low)/m
    assert value<=opt and value>=opt-eps*(2+Q(m,k)**2)
    return value, sum(sol["p",h]==0 and sol["x",h]>0 for h in amount)


def constructing(m,k,kind,ratio,tree):
    tags,levels,children=tree
    lp=LP()
    # Probability flow and unit conditional likelihoods on low tag histories.
    for h,cc in children.items():
        for var in ("p","x"):
            lp.row([((var,g),1) for g in cc]+[(("p",h),-1)],eq=True)
    if kind=="mean":
        lp.row([(("p",h),1) for level in levels[1:] for h in level if h[-1][1]]
               +[(("p",()),-k)])
    else:
        for t,nodes in enumerate(levels[1:],1):
            for j in sorted(set(a[0] for a in tags[t-1])):
                block=[h for h in nodes if h[-1][0]==j]
                flow=[(("p",h),1) for h in block]
                lp.row(flow+[(("x",h),-1) for h in block],eq=True)
                prev=[h for h in levels[t-1] if not h or h[-1][0]-h[-1][1]==j]
                lp.row(flow+[(("p",h),-1) for h in prev],eq=True)
    # Bellman dominance for low. Stop spending at zero. Root has no score.
    for level in levels[1:]:
        for h in level:
            for j in range(1,k+1):
                for i in (0,1):
                    row=[(("U",h,j),-1)]
                    if i: row.append((("x",h),1))
                    if j>i:
                        row.extend((("U",g,j-i),1) for g in children.get(h,[]))
                    lp.row(row)
    charge=[(("U",h,k),1) for h in levels[1]]
    obj={("x",h):-1 for level in levels[1:] for h in level if h[-1][1]}
    if ratio:
        # Normalize the low value to one, scale total probability as needed.
        lp.row(charge,1)
    else:
        lp.row([(("p",()),1)],1,True)
        obj.update(dict(charge))
    v,sol=lp.solve(obj,with_solution=True)
    opt=-v if ratio else -v/m
    return opt,check_witness(m,k,kind,levels,children,sol,ratio,opt)


def free(key,coefficient=1):
    return [((key,"+"),coefficient),((key,"-"),-coefficient)]


def bounding(m,k,kind,ratio,tree):
    # A direct proof using a causal low policy y, a shadow value of each
    # high capacity, and a separate price for the conditional mean at j.
    tags,levels,children=tree
    lp=LP()
    for level in levels[1:]:
        for h in level:
            if ratio:
                lp.row([(("y",h),1),("C",-1)])
            else:
                lp.row([(("y",h),1)],1)
    for h in levels[-1]:
        path=[(("y",h[:t]),1) for t in range(1,m+1)]
        if ratio:
            lp.row(path+[("C",-k)])
        else:
            lp.row(path,k)
    for h,cc in children.items():
        t=len(h)
        for g in cc:
            j,i=g[-1]
            # A covers the coefficient of L, D-A the constant term.
            first=[(("y",g),-1)]+free(("A",h),-1)
            second=free(("A",h))+free(("D",h),-1)
            if g in children:
                second+=free(("D",g))
            if kind=="mean":
                if i: second+=[("fee",-1)]
            else:
                first+=free(("q",t,j),-1)
                second+=free(("q",t,j))+free(("V",t,j),-1)
                if t+1<m:
                    second+=free(("V",t+1,j-i))
            lp.row(first,-i)
            lp.row(second)
    total=free(("D",()))+([("fee",k)] if kind=="mean" else free(("V",0,k)))
    if ratio:
        lp.row(total)
        return lp.solve({"C":1})
    return lp.solve(dict(total))/m


def run(m,k,kind,ratio):
    tree=make_tree(m,k,kind)
    opt,(witness,zeros)=constructing(m,k,kind,ratio,tree)
    certificate=bounding(m,k,kind,ratio,tree)
    assert opt==certificate,(m,k,kind,ratio,opt,certificate)
    if k==m: assert opt==int(ratio)
    return (m,k,kind,"ratio" if ratio else "difference",opt,zeros,
            str((witness*10**8).__floor__()/10**8))


def main(out,largest):
    rows=[]
    for m in range(1,largest+1):
        for k in range(1,m+1):
            if k==m and m>3:
                continue
            for ratio in (False,True):
                for kind in ("mean","separate"):
                    row=run(m,k,kind,ratio)
                    print(*row,flush=True)
                    rows.append(row)
                assert rows[-1][4]<=rows[-2][4]
    with out.open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(("m","k","comparison","quantity","optimum","singular_nodes","smoothed_lower"))
        w.writerows(rows)
    print("PASS",len(rows),"rational tag constructions, matching policy bounds and smoothed witnesses")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--largest",type=int,default=4)
    args=parser.parse_args()
    main(args.out,args.largest)
