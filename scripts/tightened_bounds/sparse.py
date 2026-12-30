"""Low-fill exact verification for the generated price inequalities."""
from fractions import Fraction as Q
from heapq import heappush,heappop


def recover(system, target):
    """Solve sparse equations with shortest row, then lowest-degree column first."""
    queue=[]
    column={key:set() for key in target}
    rows={}
    for index,(terms,rhs) in enumerate(system):
        row={k:Q(a) for k,a in terms.items() if k in column and a}
        if not row:
            assert rhs==0
            continue
        for k in row:
            column[k].add(index)
        rows[index]=(row,Q(rhs))
        heappush(queue,(len(row),index))
    stack=[]
    while queue:
        width,index=heappop(queue)
        if index not in rows or width!=len(rows[index][0]):
            continue
        row,rhs=rows.pop(index)
        key=min(row,key=lambda k: len(column[k]))
        coef=row.pop(key)
        rhs/=coef
        row={k:c/coef for k,c in row.items()}
        stack.append((key,row,rhs))
        for k in row:
            column[k].remove(index)
        for i in sorted(column.pop(key)-{index}):
            other,value=rows[i]
            a=other.pop(key)
            value-=a*rhs
            for k,c in row.items():
                if k not in other:
                    column[k].add(i)
                other[k]=other.get(k,0)-a*c
                if not other[k]:
                    del other[k]
                    column[k].remove(i)
            if other:
                rows[i]=(other,value)
                heappush(queue,(len(other),i))
            else:
                assert not value
                del rows[i]
    assert not column
    answer={}
    for key,row,rhs in reversed(stack):
        answer[key]=rhs-sum(a*answer[k] for k,a in row.items())
    return answer


def verify(lp,sol):
    constraints=lp.le+lp.eq
    primal={t:float(sol.x[j]) for t,j in lp.vars.items()}
    dual=[-float(x) for x in (*sol.ineqlin.marginals,*sol.eqlin.marginals)]
    act1=[i for i,(row,b) in enumerate(constraints)
          if abs(sum(float(c)*primal[t] for t,c in row.items())-float(b))<1e-9]
    labels=[t for t,val in primal.items() if abs(val)>1e-10]
    exact=dict.fromkeys(lp.vars,Q(0))
    exact.update(recover([constraints[i] for i in act1],labels))
    assert min(exact.values())>=0
    for i,(row,b) in enumerate(constraints):
        value=sum(a*exact[t] for t,a in row.items())
        assert value<=b and (i<len(lp.le) or value==b)
    columns={t:{} for t in lp.vars}
    used=[i for i,val in enumerate(dual) if abs(val)>1e-10]
    for i in used:
        for t,a in constraints[i][0].items():
            columns[t][i]=a
    act2=[(col,-int(t=='c')) for t,col in columns.items()
          if abs(int(t=='c')+sum(float(a)*dual[i] for i,a in col.items()))<1e-9]
    weights=recover(act2,used)
    assert all(w>=0 or i>=len(lp.le) for i,w in weights.items())
    for t,col in columns.items():
        assert int(t=='c')+sum(a*weights[i] for i,a in col.items())>=0
    assert exact['c']==-sum(w*constraints[i][1] for i,w in weights.items())
    return exact
