"""Deterministic finite-dimensional check of the R11 relative-determinant
linear response identity. This is NOT a 3D Maxwell field solver.
"""
import json
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
M=np.array([[1,2,0,0,0,1],[0,1,1,0,1,0],[1,0,1,1,0,0],[0,1,0,1,1,0],[0,0,1,1,0,2],[1,1,0,0,2,1]],dtype=float)
P=M.T@M/7.
D=np.diag([0.30,0.25,0.15,0.28,0.20,0.33])
B=np.eye(6)+D@P@D
BA=B[:3,:3];BB=B[3:,3:]
UA=D[:3,:3];UB=D[3:,3:];U=np.vstack([UA,UB]);
def ld(A):
 s,v=np.linalg.slogdet(A); assert s>0
 return v
F0=ld(B)-ld(BA)-ld(BB)
Q=np.trace(U.T@np.linalg.solve(B,U))-np.trace(UA.T@np.linalg.solve(BA,UA))-np.trace(UB.T@np.linalg.solve(BB,UB))
assert abs(Q)>1e-6
rows=[]
for e in [0.1,0.05,0.025,0.0125]:
    Fe=ld(B-e*U@U.T)-ld(BA-e*UA@UA.T)-ld(BB-e*UB@UB.T)
    deriv=(Fe-F0)/e
    err=abs(deriv+Q)
    rows.append({'epsilon':e,'finite_difference_derivative':deriv,'analytic_derivative':-Q,'absolute_error':err})
    print(f'eps={e:.7f} finite-slope={deriv:+.12e} analytic={-Q:+.12e} error={err:.3e}')
assert rows[-1]['absolute_error'] < rows[0]['absolute_error']
(root/'results/r11_finite_rank_check.json').write_text(json.dumps({'Q':float(Q),'rows':rows,'scope':'finite-matrix determinant lemma; not a continuum Maxwell proof'},indent=2)+'\n')
print('R11 finite-rank determinant identity: PASS')
