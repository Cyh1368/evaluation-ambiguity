"""Verify disjoint group and remaining mass conservation on the uniform prior."""
from ast import literal_eval
from csv import DictReader
from fractions import Fraction as Q
from math import comb
from pathlib import Path


def replay(m,k,r,rows):
    if not rows: return Q(0)
    ell=k-r+1
    assert rows[-1][0]==1
    n=m
    won=spent=blank=Q(0)
    for t,(rate,w) in enumerate(rows):
        assert r*(ell+1)<=w<=n-r
        a=Q(str(rate))
        assert 0<a<=1 and (a==1)==(t+1==len(rows))
        # Partition by count i in the first occupied window.
        cells=[Q(comb(w,i)*comb(n-w,r-i)) for i in range(1,r+1)]
        y=sum(i*b for i,b in enumerate(cells,1))/w
        groups=ell*y
        yes=cells.copy()
        yes[-1]=max(groups,cells[-1])
        yes[0]=w*y-sum(i*b for i,b in enumerate(yes,1) if i>1)
        assert min(yes)>=0
        outside=yes.copy()
        outside[-1]-=groups
        assert min(outside)>=0
        assert sum(i*b for i,b in enumerate(outside,1))==(w-r*ell)*y
        assert all(c>=a*b for b,c in zip(yes,cells))
        if a<1:
            no=[(c-a*b)/(1-a) for c,b in zip(cells,yes)]
            assert sum(i*b for i,b in enumerate(no,1))==w*y
        else:
            assert yes==cells
            no=[]
        reach=comb(m,r)-spent-blank
        assert reach>=sum(no) and reach>=sum(yes)
        blank+=a*(reach-sum(yes))
        spent+=sum(cells)
        won+=a*groups
        n-=w
    assert blank==comb(n,r) and spent+blank==comb(m,r)
    return won/comb(k,r)


if __name__=='__main__':
    root=Path('data/processed/sharp-asymptotics')
    with (root/'mixed.csv').open() as fh:
        old={(d['m'],d['k'],d['r']):float(d['best']) for d in DictReader(fh)}
    improved=active=0
    with (root/'prefix.csv').open() as fh:
        for row in DictReader(fh):
            key=tuple(row[t] for t in ('m','k','r'))
            base=old.pop(key)
            params=literal_eval(row['design'])
            val=replay(*map(int,key),params)
            active+=int(bool(params))
            improved+=int(float(val)>base)
            assert float(val)==float(row['candidate'])
            assert float(row['best'])==max(base,float(val))
    assert not old
    print('Prefix cells 27, feasible',active,'improved',improved)
