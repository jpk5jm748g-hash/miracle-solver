"""Rational finite-temperature bounds for the confined piecewise-linear model."""
from pathlib import Path
from fractions import Fraction as F
import json
from r007_thermal_bounds import logq
from r007_pairing_verify import P0,floor,ceil
ROOT=Path(__file__).resolve().parent; D=10**32; KB=F('0.00008617333262145')
def down(x):return F(floor(D*x),D)
def up(x):return F(ceil(D*x),D)
def expneg(x):
    assert x>=0
    if x>=128:return F(0),F(1,2**128)
    k=0
    while x>1:x/=2;k+=1
    t=s=F(1)
    for j in range(1,33):t=-t*x/j;s+=t
    l,h=down(s-t*x/33),up(s); assert 0<=l<=h<=1
    for _ in range(k):l,h=down(l*l),up(h*h)
    return l,h
rows=[]
for r in json.loads((ROOT/'r009_frozen_nuclear.json').read_text()):
    E=[(F(x['lower_eV']),F(x['upper_eV'])) for x in r['levels']]; c=F(r['kinetic_prefactor_eV'])*P0
    for T in [300,1000]:
        t=KB*T; l0,h0=E[0];assert c*49>h0
        lo=F(1)+sum(expneg((h-h0)/t)[0] for l,h in E[1:]); hi=F(1)+sum(expneg((l-l0)/t)[1] for l,h in E[1:]);
        # Dirichlet kinetic eigenvalues give E_{n-1}>=c n^2; ratio after n=7 is <= exp(-15 c/t).
        tail=expneg((49*c-l0)/t)[1]/(1-expneg(15*c/t)[1]);hi+=tail
        a=l0-t*logq(up(hi))[1]; b=h0-t*logq(down(lo))[0];assert a<b
        a=F(floor(a*10**9),10**9);b=F(ceil(b*10**9),10**9)
        rows.append(dict(a_A=r['a_A'],T_K=T,lower_eV=str(a),upper_eV=str(b),lower=float(a),upper=float(b),omitted_partition_ratio_upper=float(tail)))
        print(rows[-1])
(ROOT/'r009_frozen_thermal.json').write_text(json.dumps(rows,indent=2)+'\n')
