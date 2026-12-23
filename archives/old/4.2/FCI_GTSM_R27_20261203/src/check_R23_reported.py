#!/usr/bin/env python3
"""Check the exact reported arithmetic, without launching an eigensolver."""
from fractions import Fraction as F
from pathlib import Path
import json, math
ROOT=Path(__file__).resolve().parent.parent
r=json.loads((ROOT/'results/R23_deepnote_certificates.json').read_text());k=r['root'];corners=r['corner_inertia']
assert len(corners)==8
for x in corners.values():
    assert x['even']+x['odd']==6 and x['det']==(-1)**x['odd']
    assert all(F(e)<F(m) for e,m in zip(x['error'],x['margin']))
for ax in range(3):
    vals=[]
    for b in '01':vals.append(math.prod(x['det'] for key,x in corners.items() if key[ax]==b))
    assert vals==([-1,-1] if ax==0 else [1,1])
assert F(k['full_gram'])<F(1,2) and F(k['pair_gram'])<F(1,2)
assert F(k['pair_residual_squared'])<F(1,10**20) and F(k['center_bound'])<F(5,10**11)
assert F(k['Linv_norm'])<154
L=[[F(x) for x in row] for row in k['L']]
def inv_norm(a):
    n=len(a);a=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i]);a[i],a[j]=a[j],a[i];u=a[i][i];a[i]=[v/u for v in a[i]]
        for j in range(n):
            if i!=j:
                u=a[j][i];a[j]=[v-u*w for v,w in zip(a[j],a[i])]
    return max(sum(abs(v) for v in row[n:]) for row in a)
j4=inv_norm(L);j3=inv_norm([[z[i] for i in (0,1,3)] for z in L[:3]])
assert j4==F(k['Linv_norm']) and j3<154
assert [x['negative'] for x in k['inertia']]==[5,7]
for x in k['inertia']:assert F(x['error'])<F(x['margin'])
g=F(k['exterior_half_width']);rho=F(1,10**10);c=F(5,10**11);out={}
for name,n,rad,d in [('plane',3,F(1,10**8),F(0)),('robust',4,F(1,10**7),F(2,10**10))]:
    if n==3:den=g-2*rho-9*rad;err=c+40*rad*rad+(rho+16*rad)**2/den
    else:den=g-2*rho-15*rad-d;err=c+64*rad*rad+2*d+(rho+28*rad+2*d)**2/den
    assert den>0 and 154*err<rad
    out[name]={'radius':str(rad),'delta':str(d),'inverse_complement_bound_denominator':str(den),'map_to_cube_ratio_upper':str(154*err/rad),'ratio_decimal_diagnostic':float(154*err/rad)}
(ROOT/'results/R23_rational_postcheck.json').write_text(json.dumps({'status':'PASS','corner_comparisons':16,'exterior_comparisons':2,'inverse_norm_4_equal_to_report':True,'cubes':out,'scope':'reported exact arithmetic only; eigensolver ran in Deepnote'},indent=2)+'\n')
print('PASS',out)
