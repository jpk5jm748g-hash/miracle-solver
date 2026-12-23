"""Energy-weighted interaction-picture certificate; exact Fraction arithmetic.
Reuse the R06 logical sequence, scaling all angles from 1/194 to 1 step.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import isqrt
import json,re,random
import numpy as np
from scipy.linalg import expm
from r04_field import sqrt_up
from r06_field_compile import route,stats,grid,write_qasm,verify_diag,diagonal,inverse_word,rccx_word
P=Path(__file__).parent
old=json.loads((P/'r06_contact.json').read_text()); N=old['N']; E=F(old['E']); T=F(old['T']); c=F(old['coefficient']); D=[k*k for k in range(-N,N+2)]; d=len(D); p=E/(N+1)**2
# Re-certify the coefficient enclosure independently of archived floating output.
def atan_bounds(q,n):
    z=F(1,q); s=sum(((-1)**j*z**(2*j+1)/F(2*j+1) for j in range(n)),F(0)); t=s+(-1)**n*z**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan_bounds(5,32); f,h=atan_bounds(239,12); pi_lo=16*a-4*h; pi_hi=16*b-4*f; g=F(old['g']); coeff=d*max(abs(c-g/(2*pi_lo)),abs(c-g/(2*pi_hi)))
assert coeff<F(6,10**15)
# Entrywise first-order midpoint quadrature bound, valid for any |t|<=T.
def q(x):
    return c*min(2*T,T**3*x*x/24,T+F(2,x)) if x else F(0)
z=sqrt_up(sum((q(x)**2 for x in D),F(0)))
z1=sqrt_up(sum((q(abs(x-y))**2/y for y in D if y for x in D),F(0)))
# Accepted vector can be unnormalized. Kinetic moment <= E, norm <= 1.
e=sqrt_up(E); w=c*sqrt_up(F(d))*(1+e*sqrt_up(sum((F(1,x) for x in D if x),F(0))))
rem=T*T*d*c*w
alg=z+e*z1+rem
baseline=F(old['tail_form_bound']); ideal=baseline+T*coeff+alg
# Build exactly one Strang step, using same R06 primitive identities.
diag,const=diagonal(D,list(range(7)),T/2);verify_diag(diag,[T*x/2 for x in D],list(range(d)),const,n=7)
pre=[('h',i) for i in range(7)]+[('x',i) for i in range(7)]
chain=[(0,1,7)]+[(k+5,k,k+6) for k in range(2,7)]
comp=[g for tri in chain for g in rccx_word(*tri)]
seq=diag+pre+comp+[('rz',12,-T*d*c)]+inverse_word(comp)+pre[::-1]+diag
# Check exact ratio to archived gate stream including all rotation signs.
oldseq=[]
for line in (P/'contact_r06.qasm').read_text().splitlines()[4:-1]:
    line=line.strip(); m=re.fullmatch(r'cx q\[(\d+)\], q\[(\d+)\];',line)
    if m:oldseq.append(('cx',*map(int,m.groups())));continue
    m=re.fullmatch(r'rz\((-?\d+)\.0/(\d+)\.0\) q\[(\d+)\];',line)
    if m:oldseq.append(('rz',int(m[3]),F(int(m[1]),int(m[2]))*old['strang_steps']));continue
    m=re.fullmatch(r'(h|x|t|tdg) q\[(\d+)\];',line);assert m;oldseq.append((m[1],int(m[2])))
assert oldseq==seq
# Deterministic finite heuristic: fixed starts and best pair swaps; no optimum claim.
weights=Counter((a,b) for op,a,*v in seq if op=='cx' for b in v)
single=len(seq)-sum(weights.values())
def dist(a,b):return abs(a%7-b%7)+abs(a//7-b//7)
def cost(p):return single+sum(v*(1 if (m:=dist(p[a],p[b]))==1 else 4*m-4) for (a,b),v in weights.items())
rng=random.Random(20261213); starts=[list(range(14))]+[rng.sample(range(14),14) for _ in range(20)];results=[]
for start in starts:
    p0=start.copy();v0=cost(p0)
    while True:
        best=(v0,tuple(p0))
        for a in range(14):
            for b in range(a+1,14):
                p1=p0.copy();p1[a],p1[b]=p1[b],p1[a];v1=cost(p1)
                if v1<best[0]:best=(v1,tuple(p1))
        if best[0]>=v0:break
        v0,p0=best[0],list(best[1])
    results.append((v0,p0))
G,placement=min(results); routed=route(seq,placement[:13],7);assert G==len(routed)
assert all(tuple(sorted(g[1:3])) in grid(14,7) for g in routed if g[0]=='cx')
write_qasm('contact_r07.qasm',seq,13);write_qasm('contact_grid_r07.qasm',routed,14)
# Exact total with conservative per-gate half-diamond budget.
eta=F(1,10**6); total=ideal+G*eta;assert total<F(1,100)
# Diagnostic numerical norm and weighted columns, not the rigorous certificate.
Dnp=np.array(D); phase=np.exp(-.5j*float(T)*Dnp); V=np.eye(d)+(np.exp(-1j*float(T*d*c))-1)*np.ones((d,d))/d
U=phase[:,None]*V*phase[None,:]; exact=expm(-1j*float(T)*(np.diag(Dnp)+float(c)*np.ones((d,d))))
err=U-exact; iv=D.index(0); other=[k for k in range(d) if k!=iv]
weighted=float(np.linalg.norm(err[:,iv])+float(e)*np.linalg.norm(err[:,other]/np.sqrt(Dnp[other])[None,:],2));assert weighted<float(alg)
def ceil(x,s=10**15):return F(-(-x.numerator*s//x.denominator),s)
out={'same_model_as':'r06_contact.json','steps':1,'dimension':d,'cutoff_modes':[-N,N+1],'coefficient_error_upper':str(ceil(coeff)),'continuum_baseline':str(baseline),'vacuum_first_order_upper':str(z),'weighted_excited_first_order_upper':str(z1),'dyson_remainder_upper':str(ceil(rem)),'algorithm_error_upper':str(ceil(alg)),'ideal_error_upper':str(ceil(ideal)),'ideal_error_decimal':float(ceil(ideal)),'logical':stats(seq,13),'grid':stats(routed,14),'placement':placement[:13],'idle':placement[13],'candidate_local_minima':results,'old_placement_gate_count':cost(list(range(14))),'eta':str(eta),'total_upper':str(ceil(total)),'total_decimal':float(ceil(total)),'per_gate_budget':float((F(1,100)-ideal)/G),'numeric_finite_weighted_diagnostic':weighted,'numeric_unrestricted_operator_error':float(np.linalg.norm(err,2)),'scope':'energy-constrained same periodic contact; single step, all 128 modes; no device measurements, no global routing optimum'}
(P/'r07_contact.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='candidate_local_minima'},indent=2))
