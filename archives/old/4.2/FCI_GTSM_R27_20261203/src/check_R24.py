#!/usr/bin/env python3
"""R24 exact rational post-check of inherited Feshbach data and new canonical patch constants.
No thermodynamic claim is proved by these finite tests; the analytical proofs are in Main/Supplement.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations, product
import json, math
ROOT=Path(__file__).resolve().parent.parent
k=json.loads((ROOT/'results/R23_deepnote_certificates.json').read_text())['root']
L=[[F(a) for a in row] for row in k['L']];r=F(1,10**7);delta=F(2,10**10);rho=F(1,10**10);g=F(k['exterior_half_width']);c=F(5,10**11)
assert F(k['Linv_norm'])<154 and F(k['center_bound'])<c and F(k['pair_residual_squared'])<rho*rho
assert [x['negative'] for x in k['inertia']]==[5,7]
assert all(F(x['error'])<F(x['margin']) for x in k['inertia'])
den=g-2*rho-15*r-delta
err=c+64*r*r+2*delta+(rho+28*r+2*delta)**2/den
assert den>0 and 154*err<r
# Traceless reduction, physical coordinate order (t,v,u) = (x,y,phi).
tr=[(L[0][j]+L[1][j])/2 for j in range(4)]
assert tr[3]<0 and sum(map(abs,tr[:3]))<F(1,5) and -tr[3]>F(99,100)
assert (-tr[3]-sum(map(abs,tr[:3])))*r>err
D=[[L[i][j]-L[i][3]*tr[j]/tr[3] for j in (0,2,1)] for i in range(4)]
A=[D[2],[-v for v in D[3]],[(x-y)/2 for x,y in zip(D[0],D[1])]]
det=sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*A[0][p[0]]*A[1][p[1]]*A[2][p[2]] for p in permutations(range(3)))
assert F(343,10**6)<det<F(344,10**6)
# Independent exact SymPy determinant, if installed. Standard library result is authoritative.
import sympy as sp
A2=sp.Matrix([[sp.Rational(v.numerator,v.denominator) for v in row] for row in A]);d2=A2.det();assert F(int(d2.p),int(d2.q))==det
patch=[]
for q,sigma,eps in product((1,3,6,20),(F(1,1000),F(1,10),F(1),F(10)),(F(1),F(1,10),F(1,10000))):
 C=12*(16+4*sigma);J=math.ceil(C);kq=q.bit_length();assert 2**kq>=q+1
 lo,hi=-J-3,J+1;n=kq*(hi-lo+1);S=9*n+6;B=2*S-2*n;T=4*S;s=eps/(4*kq);d=eps/2;R=C+T+16*B/d+1
 assert s<=F(1,4) and lo+s+2<-C and hi>C
 # For any lambda in [-C,C], choose floor(lambda-1/2); verify all intervals intersected by this range.
 for a in range(lo,hi+1):
  l=max(-C,F(a)+F(1,2));h=min(C,F(a)+F(3,2))
  if l<=h:assert a+s<l and h<a+2
 assert R-C-T-16*B/d==1 and kq*s+d<eps and 24*S>=24*n
 patch.append({'q':q,'sigma':str(sigma),'epsilon':str(eps),'active_sites':n,'barriers':B,'R':str(R),'trial_dimension':2**kq})
# Explicit finite charge-exchange/sorted increment logic on a small generic toy.
# For given active charge, minimization is the sorted sequence of additions a_min,a_max+2.
energies=[(F(-3),F(-29,10)),(F(-2),F(-19,10)),(F(-1),F(-9,10)),(F(0),F(1,10)),(F(1),F(11,10))]
inc=sorted([z for a,b in energies for z in (min(a,b),max(a,b)+2)])
best={}
for o in product(range(4),repeat=len(energies)):
 m=sum((v&1)+((v>>1)&1) for v in o);E=sum(a*(v&1)+b*((v>>1)&1)+2*(v==3) for (a,b),v in zip(energies,o));best[m]=min(best.get(m,E),E)
assert all(best[m]==sum(inc[:m]) for m in range(len(inc)+1))
out={'status':'PASS','scope':'exact rational post-check; prior Deepnote witness data retained, not recomputed here','degree':{'orientation':'physical x,y,phi; lower band iTr(P[dP,dP])','determinant':str(det),'det_lower':'343/1000000','det_upper':'344/1000000','charge':1,'inversion_partner_charge':-1,'boundary_error_ratio_upper':str(154*err/r),'trace_slope':str(tr[3]),'trace_parameter_l1':str(sum(map(abs,tr[:3]))),'sympy_version':sp.__version__},'patch_parameter_checks':len(patch),'patch_records':patch,'toy_exact_charge_enumeration':4**len(energies)}
(ROOT/'results/R24_exact.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS: exact determinant and independent SymPy; patch constants',len(patch),'; toy configurations',4**len(energies))
