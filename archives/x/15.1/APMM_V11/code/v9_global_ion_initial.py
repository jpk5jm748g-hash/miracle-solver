#!/usr/bin/env python3
"""Global clamped H2+ lower bound; exact Bernstein check of designed supersolutions."""
from v8_prolate_design import optimize
from v8_spectral import cert
from fractions import Fraction as F
import numpy as np,json
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
Rs=['.75','.85','1','1.2','1.4','1.6','1.8','2','2.2','2.4','2.7','3','3.4','3.8','4.3','5','6','7','8']
results=[]; bounds=[]
for r in Rs:
 R=float(r); target=-.70-1/R if R<8 else -.70
 p=np.floor(np.sqrt(-target/2)*R*1e6)/1e6
 a,f,s=optimize(R,0,p,n=4)
 row=dict(R=r,l=0,p=format(p,'.6f'),radial=[format(x,'.12g') for x in a[:4]],angular=[format(x,'.12g') for x in a[4:8]])
 E,cr=cert(row)
 results.append(dict(design=row,certificate=cr));bounds.append(E+1/F(r));print(r,float(E),float(E+1/F(r)),cr['sum_upper'],flush=True)
small=F(-2)+1/F(Rs[0]);large=F(results[-1]['certificate']['energy_exact']);intervals=[]
for j in range(len(Rs)-1):
 a,b=F(Rs[j]),F(Rs[j+1]);m=min(bounds[j:j+2]);l=m*(1+(b-a)**2/(4*a*a));intervals.append(dict(a=str(a),b=str(b),lower_exact=str(l),lower=float(l)))
G=min(small,large,*[F(x['lower_exact']) for x in intervals]);assert G>F('-.72'),G
out=dict(certificates=results,intervals=intervals,small_R_lower=str(small),large_R_lower=str(large),global_exact=str(G),global_float=float(G),scope='Clamped H2+ with nuclear repulsion; mobile lower bound by nonnegative nuclear kinetic energy. Uses standard one-electron two-centre electronic-energy monotonicity for large R.')
(D/'v9_global_ion_initial.json').write_text(json.dumps(out,indent=2));print('GLOBAL',float(G),flush=True)
