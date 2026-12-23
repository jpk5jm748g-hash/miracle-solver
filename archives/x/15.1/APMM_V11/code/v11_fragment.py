"""Two-centre exact rational prolate certificates and IMS; no monotonicity input.
All endpoint data are independently rechecked by the inherited exact Bernstein verifier.
"""
from v8_prolate_design import optimize
from v8_spectral import cert
from fractions import Fraction as F
import numpy as np,json
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
base=json.load(open(D/'v9_global_ion.json')); prior={};checked=[]
for x in base['certificates']:
    E,cr=cert(x['design']);assert E==F(x['certificate']['energy_exact']);prior[F(x['design']['R'])]=E;checked.append(cr)
rows=[]
for R,target in [(15,-.595),(22,-.58),(30,-.58),(35,-.57)]:
    p=np.ceil(np.sqrt(-target/2)*R*1e6)/1e6
    ok=False
    for n in (4,6,8,10):
        a,f,s=optimize(R,0,p,n=n)
        row=dict(R=str(R),l=0,p=format(p,'.6f'),radial=[format(x,'.12g') for x in a[:n]],angular=[format(x,'.12g') for x in a[n:2*n]])
        print('attempt',R,n,f,s,flush=True)
        try:E,cr=cert(row)
        except AssertionError:continue
        rows.append(dict(design=row,certificate=cr));prior[F(R)]=E;ok=True;break
    if not ok:raise RuntimeError(f'certificate failure R={R}')
# IMS partition transition between x=+-R/8. Far nucleus >=3R/8,
# sum squared partition gradients <=(2pi/R)^2; kinetic penalty <=2pi^2/R^2 <20/R^2.
# E_e >= -1/2-8/(3R)-20/R^2 for all R; use tail at R>=40.
prior[F(40)]=-F(1,2)-F(8,120)-F(20,1600)
def exact_bounds(rep):
    pts=sorted(prior); vals=[('0<R<=3/4',-2+F(rep)/pts[0])];
    for a,b in zip(pts,pts[1:]):
        A=prior[a]+F(rep)/a;B=prior[b]+F(rep)/b
        # exact minimum of affine chord / R^2; R^2(E_e+rep/R) concave.
        c=(b*b*B-a*a*A)/(b-a);d=a*a*A-c*a;rs=[a,b]
        if c and a<(-2*d/c)<b:rs.append(-2*d/c)
        vals.append((f'{a}<=R<={b}',min(c/r+d/r**2 for r in rs)))
    vals.append(('R>=40',prior[F(40)]+F(rep,40)))
    b=min(v for _,v in vals)
    return b,[dict(region=s,exact=str(v),lower=float(v)) for s,v in vals]
B1,V1=exact_bounds(1);B2,V2=exact_bounds(2);three=F(9,4)*B2
assert B1>=F(-2,3),(B1,V1);assert three>F('-1.19865'),three
out=dict(new_certificates=rows,rechecked_old_certificates=checked,ordinary_repulsion_intervals=V1,ordinary_repulsion_lower_exact=str(B1),ordinary_repulsion_lower=float(B1),enhanced_repulsion_intervals=V2,enhanced_repulsion_lower_exact=str(B2),enhanced_repulsion_lower=float(B2),three_proton_one_electron_lower_exact=str(three),three_proton_one_electron_lower=float(three),trial_upper=-1.19865,margin_exact=str(three-F('-1.19865')),scope='All clamped geometries of H3^{2+} via pair decomposition, nonnegative nuclear kinetic energy extends to mobile. Other H3+ fragments still open, notably H2+proton. Exact rational certificates, no two-centre monotonicity premise.')
(D/'v11_fragment.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k not in ['new_certificates','rechecked_old_certificates']},indent=2))
