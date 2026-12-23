#!/usr/bin/env python3
"""Independent high-precision numerical d=6 SIC diagnostic.

This does NOT certify an exact algebraic SIC: ten locally chosen real
constraint equations are solved numerically, then all 35 nonidentity
Weyl overlaps and all 1296 Gram entries are checked numerically.
Needs mpmath. Working precision 105 decimal digits.
"""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps=105
D=6
W=mp.e**(2j*mp.pi/D)
pqs=[(p,q) for p in range(D) for q in range(D) if (p,q)!=(0,0)]
selected=[(0,3),(3,3),(3,0),(1,1),(0,5),(4,5),(3,1),(5,2),(2,4),(1,3)]
rows=[pqs.index(x) for x in selected]
# 15-digit warm start obtained with standard double-precision least squares.
z_approx=[
 0.223860799627840+0j,
 0.246267117484749-0.0946426336359366j,
 -0.402597573822148+0.171421959595284j,
 -0.188208415028672-0.0810547626543437j,
 0.599115434339826-0.297420544938361j,
 0.0512229762293723+0.443618041685910j]
a=[complex(z/z_approx[0]) for z in z_approx[1:]]
initial=tuple([mp.mpf(str(z.real)) for z in a]+[mp.mpf(str(z.imag)) for z in a])
weights=[[W**(q*j) for j in range(D)] for p,q in pqs]

def make_z(v):
 a=[mp.mpc(1)]+[mp.mpc(v[j],v[j+5]) for j in range(5)]
 denom=mp.sqrt(sum(abs(z)**2 for z in a))
 return [z/denom for z in a]

def resid(v):
 z=make_z(v)
 out=[]
 for k,(p,q) in enumerate(pqs):
  c=mp.fsum([mp.conj(z[(j+p)%D])*z[j]*weights[k][j] for j in range(D)])
  out.append(mp.re(c*mp.conj(c))-mp.mpf(1)/7)
 return out

root=mp.findroot(lambda *v: tuple(resid(v)[i] for i in rows),initial,
                 tol=mp.mpf('1e-85'), maxsteps=50,solver='mdnewton',verify=True)
z=make_z(root)
max_weyl=max(abs(s) for s in resid(root))
vectors=[]
for p in range(D):
 for q in range(D):
  vectors.append([W**(q*((j-p)%D))*z[(j-p)%D] for j in range(D)])
G=mp.matrix([[sum(mp.conj(vectors[j][a])*vectors[k][a] for a in range(D))
             for k in range(D*D)] for j in range(D*D)])
max_gram=max(abs(abs(G[j,k])**2-(1 if j==k else mp.mpf(1)/7))
             for j in range(D*D) for k in range(D*D))
G2=G*G
max_quad=max(abs(G2[j,k]-D*G[j,k]) for j in range(D*D) for k in range(D*D))
output={'dimension':D,'working_decimal_digits':mp.mp.dps,
 'selected_ten_numerical_equations':[list(t) for t in selected],
 'fiducial_components_95decimal':[[mp.nstr(mp.re(v),95),mp.nstr(mp.im(v),95)] for v in z],
 'max_35_weyl_overlap_squared_residual':mp.nstr(max_weyl,15),
 'max_1296_gram_modulus_squared_residual':mp.nstr(max_gram,15),
 'max_1296_gram_quadratic_residual':mp.nstr(max_quad,15),
 'exact_algebraic_certificate':False,
 'status':'NUMERICAL ONLY: Grassl 2004 provides independent known exact existence'}
rootdir=Path(__file__).resolve().parents[1]
(rootdir/'certificates'/'d6_numerical_100digits.json').write_text(json.dumps(output,indent=2))
print(json.dumps({'max_35_weyl':output['max_35_weyl_overlap_squared_residual'],
 'max_gram_modsq':output['max_1296_gram_modulus_squared_residual'],
 'max_gram_quadratic':output['max_1296_gram_quadratic_residual'],
 'exact_certificate':False},indent=2))
