from pathlib import Path
import json,mpmath as mp
ROOT=Path(__file__).resolve().parent
r=json.loads((ROOT/'control_optimization.json').read_text())
mp.mp.dps=50
N=len(r['controls']);step=mp.mpf(str(r['T_dimensionless']))/N
D=mp.diag([0,0,1]);V=mp.matrix([[0,1,0],[1,0,1],[0,1,0]])
T=mp.expm(-mp.j*mp.pi/4 * mp.matrix([[0,0,0],[0,0,1],[0,1,0]]))
U=mp.eye(3)
for uj in r['controls']:
 U=mp.expm(-mp.j*step*(D+mp.mpf(str(uj))*V))*U
E=U-T
frob=mp.sqrt(sum(abs(z)**2 for z in E))
phase=mp.arg(sum(mp.conj(T[i,j])*U[i,j] for i in range(3) for j in range(3)))
E2=mp.exp(-mp.j*phase)*U-T
frob_aligned=mp.sqrt(sum(abs(z)**2 for z in E2))
unitary_error=mp.sqrt(sum(abs(z)**2 for z in U.transpose_conj()*U-mp.eye(3)))
print('50dps Frobenius raw:',mp.nstr(frob,35))
print('50dps Frobenius aligned:',mp.nstr(frob_aligned,35))
print('50dps unitarity:',mp.nstr(unitary_error,10))
rpt={'dps':50,'phase_radians':mp.nstr(phase,35),'frobenius_aligned':mp.nstr(frob_aligned,35),'unitarity_frobenius':mp.nstr(unitary_error,20),'note':'High precision propagation verifies stored decimal pulse values; it does not rigorously enclose manufacturing errors.'}
(ROOT/'high_precision.json').write_text(json.dumps(rpt,indent=2))
