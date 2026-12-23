"""Exact global static-field certificate using the inherited V14 polynomials.
All outputs are dimensionless spin-model quantities, not chemical yields.
"""
import json, math, sys
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parents[1]
d=json.loads((root/'results/static_spin_exact_v14.json').read_text())
p,q=[list(map(int,d['polynomial_coefficients_ascending'][k])) for k in ('P','Q')]
def conv(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b): c[i+j]+=x*y
 return c
def diff(a):return [i*a[i] for i in range(1,len(a))]
r=[a-b for a,b in zip(conv(diff(p),q),conv(p,diff(q)))];
while r[-1]==0:r.pop()
sg=[1 if v>0 else -1 for v in r if v]
assert all(v>0 for v in q) and sg[0]==-1 and sg[-1]==1 and sum(a!=b for a,b in zip(sg,sg[1:]))==1
# Descartes gives at most one positive root, endpoint signs ensure exactly one.
def val(a,x):
 y=F(0)
 for c in a[::-1]:y=y*x+c
 return y
def sign_at(a,x):
 # Homogeneous integer Horner avoids per-term rational reduction.
 n,d=x.numerator,x.denominator;z=a[-1];dd=d
 for c in a[-2::-1]:z=z*n+c*dd;dd*=d
 return (z>0)-(z<0)
l=F(0);u=F(1)
while sign_at(r,u)<0:u*=2
for _ in range(70):
 m=(l+u)/2
 if sign_at(r,m)<0:l=m
 else:u=m
assert sign_at(r,l)<0 and sign_at(r,u)>0
# Safe interval Horner with 0<=l<=u, allowing signed coefficients.
def interval(a,l,u):
 lo=hi=F(a[-1])
 for c in a[-2::-1]:
  t=(lo*l,lo*u,hi*l,hi*u);lo=min(t)+c;hi=max(t)+c
 return lo,hi
pl,pu=interval(p,l,u);ql,qu=interval(q,l,u);assert pl>0 and ql>0
fl,fu=pl/qu,pu/ql
f0=F(p[0],q[0]);fi=F(p[-1],q[-1]);bmax=F(900000,2272);xmax=bmax*bmax
fend=val(p,xmax)/val(q,xmax);assert xmax>u and fend>f0
# The physical field scale is a rounded ESR conversion, not an exact physical constant.
# The design recovery scales linearly with spin branching when every other coefficient is frozen.
base=json.loads((root/'results/transport_certificate_v14.json').read_text());yl,yu=map(F,base['zero_field_no_sound_yield_enclosure'])
Clo,Chi=yl/f0,yu/f0
rows=[]
for s in [F(0),F(1,10),F(1,4),F(31,71),F(1)]:
 if s<F(1,4):lo=(1-s+(4*s-1)*fu)/3;hi=(1-s+(4*s-1)*fl)/3;label='unique absolute field at spin minimum'
 elif s==F(1,4):lo=hi=F(1,4);label='all fields'
 else:lo=hi=(1-s+(4*s-1)*fend)/3;label='upper field endpoint (900 mT domain)'
 rows.append(dict(singlet_fraction=str(s),target_branch_interval=[float(lo),float(hi)],optimum=label,frozen_transport_recovery_interval=[float(Clo*lo),float(Chi*hi)]))
out=dict(scope='Inherited one-sided equal-rate model, k/abs(A)=1, mixed electron S/T isotropic within T, no real rate claim. Full positive b axis root count, static fields only.',denominator_sign_count=len(q),derivative_degree=len(r)-1,derivative_negative=sg.count(-1),derivative_positive=sg.count(1),positive_root_count=1,x_bracket=[str(l),str(u)],b_min_approx=math.sqrt(float((l+u)/2)),B_min_mT_approx=2.272*math.sqrt(float((l+u)/2)),singlet_min_bracket=[float(fl),float(fu)],singlet_min_exact_bracket=[str(fl),str(fu)],singlet_zero=str(f0),singlet_infty=str(fi),singlet_end_900mT=float(fend),singlet_end_exact=str(fend),singlet_global_supremum=float(fi),triplet_global_max_bracket=[float((1-fu)/3),float((1-fl)/3)],triplet_zero=float((1-f0)/3),triplet_900mT=float((1-fend)/3),triplet_highfield_limit=float((1-fi)/3),frozen_transport_coefficient=[float(Clo),float(Chi)],preparation_rows=rows,python=sys.version)
# retain large exact data but omit on console
(root/'results/preparation_global_v15.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['singlet_min_exact_bracket','singlet_end_exact']},indent=2))
