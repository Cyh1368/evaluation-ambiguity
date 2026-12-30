"""Independent certificate check. Rational log bounds, no Decimal arithmetic."""
import csv
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
source = Path(__file__).resolve().parents[2]/"data/processed/evaluation-ambiguity-review/linked_constant.csv"

def log12(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    t = z
    value = Q(0)
    for i in range(50):
        value += 2*t/(2*i+1)
        t *= z*z
    return value, value+2*t/(101*(1-z*z))

def logsmall(x):
    assert 0 < x <= 1
    k = 0
    while x < 1:
        k += 1
        x *= 2
    a,b = log12(x)
    c,d = log12(Q(2))
    return a-k*d,b-k*c

D=10**50
with source.open() as f:
    data = list(csv.DictReader(f))
assert [int(row["N"]) for row in data] == [128,2048,65536]
for row in data:
    N=int(row["N"])
    lo=hi=last_lo=last_hi=int(row["p_ticks"])
    total_lo=total_hi=D-lo
    for _ in range(1,N):
        last_lo=last_lo*lo//D
        last_hi=-((-last_hi*hi)//D)
        lo+=last_lo
        hi+=last_hi
        total_lo+=D-hi
        total_hi+=D-lo
    assert 0<last_lo<=last_hi<=hi<=D and 0<lo<=hi
    assert [lo,hi,last_lo,last_hi,total_lo,total_hi]==[int(row[c]) for c in
        ("s_lo","s_hi","f_lo","f_hi","a_lo","a_hi")]
    loss=Q(4,N)+Q((N+2)*last_hi,D)
    tangent=Q(D-lo,lo)*Q(total_hi,D)
    assert loss<=Q(row["tail"]) and tangent<=Q(row["tangent"])
    lower=Q(total_lo,D)+logsmall(Q(last_lo,D))[0]-loss
    upper=Q(total_hi,D)+logsmall(Q(last_hi,D))[1]+tangent
    assert Q(row["C_lo"])<=lower<=upper<=Q(row["C_hi"])
    print("PASS exact C enclosure", N, row["C_lo"], row["C_hi"])
