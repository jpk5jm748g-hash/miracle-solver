"""Exact rational prolate tests plus elementary IMS for enhanced nuclear repulsion.
Uses inherited two-centre ground monotonicity, as in V9, on R in [8,15].
"""
from v8_prolate_design import optimize
from v8_spectral import cert
from fractions import Fraction as F
import numpy as np,json
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
base=json.load(open(D/'v9_global_ion.json'));prior={F(x['design']['R']):F(x['certificate']['energy_exact']) for x in base['certificates']}
rows=[]
for R,target in [(15,-.595),(30,-.58)]:
    p=np.ceil(np.sqrt(-target/2)*R*1e6)/1e6
    ok=False
    for n in (4,6,8,10):
        a,f,s=optimize(R,0,p,n=n)
        row=dict(R=str(R),l=0,p=format(p,'.6f'),radial=[format(x,'.12g') for x in a[:n]],angular=[format(x,'.12g') for x in a[n:2*n]])
        print('attempt',R,n,f,s,flush=True)
        try:E,cr=cert(row)
        except AssertionError: continue
        rows.append(dict(design=row,certificate=cr));prior[F(R)]=E;ok=True;break
    if not ok:raise RuntimeError(f'certificate failure R={R}')
# For clamped single-electron two-centre H: R^2(E_e +2/R) is concave by dilation.
# For R>=40 IMS with partition transition between x=+-R/8 along the internuclear axis:
# each far nucleus >=3R/8, sum squared partition gradients <=(2pi/R)^2,
# half penalty <=2pi^2/R^2 <20/R^2. E_e+2/R >= -.5-2/(3R)-20/R^2.
vals=[('0<R<=7',F(-2,3)+F(1,7)),('7<=R<=8',min(prior[F(7)]+F(2,7),prior[F(8)]+F(2,8))*(1+F(1,196))),('8<=R<=15',prior[F(8)]+F(2,15)),('15<=R<=30',prior[F(15)]+F(2,30)),('30<=R<=40',prior[F(30)]+F(2,40)),('R>=40',-F(1,2)-F(2,120)-F(20,1600))]
bound=min(v for _,v in vals);three=F(9,4)*bound
assert three>F('-1.19865'),three
out=dict(new_certificates=rows,interval_bounds=[dict(region=s,exact=str(v),lower=float(v)) for s,v in vals],enhanced_repulsion_lower_exact=str(bound),enhanced_repulsion_lower=float(bound),three_proton_one_electron_lower_exact=str(three),three_proton_one_electron_lower=float(three),trial_upper=-1.19865,scope='All clamped geometries of H3^{2+} via pair decomposition, nonnegative nuclear kinetic energy extends to mobile. Other H3+ fragments still open, notably H2+proton. Uses inherited H2+ global and two-centre ground monotonicity.')
(D/'v11_fragment.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
