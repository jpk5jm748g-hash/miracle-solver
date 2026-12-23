#!/usr/bin/env python3
"""Exact re-certification of the known Grassl d=6 SIC (quant-ph/0406175v2, Fig. 1)."""
from sympy.polys.rings import ring
from sympy import QQ
import json
from pathlib import Path
R,b,a,s,r,i=ring('b,a,s,r,i',QQ)
G=[b**3-(r*s-3)*b/28+(21-5*r*s)*a/126,a**2-(3*r*s+9)/224,s**2-7,r**2-3,i**2+1]
def red(p): return R(p).rem(G)
def conj(p): return R.from_dict({m:(-1)**m[-1]*c for m,c in p.items()})
def mul(p,q): return red(p*q)
w=(1+i*r)/2
assert red(w**3+1)==0 and red(w*conj(w)-1)==0
h=r*s
v=[
((336*(s-h)*a-42*h-42*r-126*s-378)*b*b+(56*(3*s-2*r+3)*a+3*h-21*r+9*s+63)*b+(168-24*h-56*r+24*s)*a+6*h+18*r-6*s-6)*i
+(336*(s+h)*a+42*h-42*r-126*s+378)*b*b+(56*(3*s-2*r-3)*a-3*h-21*r+9*s-63)*b+(24*h-56*r+24*s-168)*a-6*h+18*r-6*s+6,
((672*(s-h)*a-168*r+504)*b*b+(28*(3*h+5*r-3*s-15)*a-42*r+126)*b+(336-48*h-112*r+48*s)*a-12*h-12*r+12*s+36)*i
-(84*h-252*r-252*s+252)*b*b+(84*(h+r-3*s-1)*a-6*h+18*s)*b-24*r+24,
6*(s-r)*i+6*h+12*r-12*s-18,
((336*(s-h)*a+126*h-42*r-126*s+126)*b*b+(56*(6-3*h-2*r+3*s)*a-9*h-21*r+9*s+63)*b+(168-24*h-56*r+24*s)*a+6*h+18*r-6*s-54)*i
+(336*(h-3*s)*a+42*h-378*r-126*s+378)*b*b+(168*(r-1)*a-3*h+63*r+9*s-63)*b+(24*h+168*r-72*s-168)*a+6-6*h-6*r+18*s,
((672*s*a+84*h-168*r+252)*b*b-((84*h-140*r+84*s-84)*a-6*h+42*r)*b-(112*r*a-48*s*a+12*r-12*s+24))*i
+(672*s*a-84*h-168*r-252)*b*b+((84*h+140*r-84*s-84)*a-6*h-42*r)*b-112*r*a+48*s*a-12*r+12*s+24,
6*(s-r)*i-6*h+18]
v=list(map(red,v))
n=red(sum(mul(x,conj(x)) for x in v))
t_print=(3*h+3*s+7*r+21)/148384
assert mul(t_print,n)==QQ(1512,4637)
t=(3*h+3*s+7*r+21)/48384
assert mul(t,n)==1, (n,mul(t,n))
wps=[red(w**j) for j in range(6)]
P=[[mul(t,mul(v[j],conj(v[k]))) for k in range(6)] for j in range(6)]
assert sum(P[j][j] for j in range(6))==1
for j in range(6):
 for k in range(6):
  assert P[j][k]==conj(P[k][j])
  assert red(sum(mul(P[j][l],P[l][k]) for l in range(6)))==P[j][k]
cs={}
for p in range(6):
 for q in range(6):
  z=red(sum(mul(mul(conj(v[(j+p)%6]),v[j]),wps[q*j%6]) for j in range(6)))
  zz=mul(t,z)
  assert zz==red(sum(mul(P[j][(j+p)%6],wps[q*j%6]) for j in range(6)))
  assert mul(zz,conj(zz))==(1 if p==q==0 else QQ(1,7)), (p,q,zz)
  cs[p,q]=zz
orb=[]
for p in range(6):
 for q in range(6):
  orb.append([[mul(wps[q*(j-k)%6],P[(j-p)%6][(k-p)%6]) for k in range(6)] for j in range(6)])
for j in range(6):
 for k in range(6):
  assert sum(Q[j][k] for Q in orb)==(6 if j==k else 0)
for g,Q in enumerate(orb):
 assert red(sum(mul(P[j][k],Q[k][j]) for j in range(6) for k in range(6)))==(1 if g==0 else QQ(1,7))
for p in range(6):
 for q in range(6):
  for pp in range(6):
   for qq in range(6):
    z=cs[(pp-p)%6,(qq-q)%6]
    assert mul(z,conj(z))==(1 if (p,q)==(pp,qq) else QQ(1,7))
for p in range(6):
 for k in range(6):
  c=red(sum(mul(P[j][(j+p)%6],P[(j+p+k)%6][(j+k)%6]) for j in range(6)))
  assert c==QQ(int(p==0)+int(k==0),7), (p,k,c)
# Exact parity-resolved cyclic Gram blocks, using two independent formulas.
for e in range(2):
 for j in range(6):
  for k in range(6):
   z=red(sum(mul(P[(j+l)%6][(k+l)%6],P[(e-j+l)%6][(e-k+l)%6]) for l in range(6)))
   assert z==QQ(int(j==k)+int(j==(e-k)%6),7), (e,j,k,z)
cert={'dimension':6,'source':'Grassl, arXiv:quant-ph/0406175v2, Fig. 1 (known exact fiducial)',
      'method':'exact rational polynomial remainder in monic triangular quotient',
      'relations':[str(x) for x in G],'normal_form_basis_size':48,
      'source_printed_normalization_squared':'(3*sqrt(21)+3*sqrt(7)+7*sqrt(3)+21)/148384',
      'source_printed_norm_squared':'1512/4637','corrected_normalization_squared':'(3*sqrt(21)+3*sqrt(7)+7*sqrt(3)+21)/48384',
      'cyclic_gram_entries':72,'normalized_trace':1,'hermiticity_entries':36,'idempotence_entries':36,
      'overlaps':36,'nonidentity_overlap_squared':'1/7','orbit_gram_pairs_by_group_law':1296,
      'twirl_entries':36,'direct_projector_overlap_checks':36,'quartic_correlation_checks':36,
      'physical_embedding':'positive real sqrt(3), sqrt(7), positive a, any real root b of the displayed monic cubic, i=+sqrt(-1); t>0',
      'status':'PASS: exact d=6 SIC; known construction independently re-certified'}
out=Path(__file__).resolve().parents[1]/'certificates'/'r18_d6_exact.json'
out.write_text(json.dumps(cert,indent=2)+'\n')
print(json.dumps(cert,indent=2))
