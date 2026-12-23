"""Two revival pulses and exact controlled-phase via an auxiliary axis rotation.
Finite excitation RWA model; local pulses ideal and instantaneous.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
P=Path(__file__).resolve().parent
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex)
rows=[]
for k in range(2,31):
 m=k*(k+1);n=k*(k+2);l0=k*k-1;l=math.sqrt(l0*l0-1)
 t=math.pi*math.sqrt(n*n-m*m);delta=2*math.pi*l/t
 eps=math.pi/(l0+l);chi=math.pi-eps
 # U_1 = controlled-Rz, U_2 = controlled-R_n (up to a storage phase)
 theta=math.acos((math.cos(chi/2)/math.sin(chi/2))**2)
 R=expm(-1j*theta*Y/2)
 V=expm(-1j*chi*Z/2)
 W=R@V@R.conj().T@V
 # W is an SU(2) with zero trace, choose equal superposition of its eigenvectors.
 vals,vecs=np.linalg.eig(W);v0=vecs[:,0];v1=vecs[:,1];assert abs(np.vdot(v0,v1))<1e-10
 probe=(v0+v1)/np.sqrt(2);a=W@probe
 overlap=abs(np.vdot(probe,a))
 # Independent reconstruction of the controlled operator from full exchange blocks.
 b1=expm(-1j*np.array([[delta,1.],[1.,0.]])*t)
 b2=expm(-1j*np.array([[delta,np.sqrt(2)],[np.sqrt(2),0.]])*t)
 phase=b2[0,0]/(b1[0,0]*b1[1,1]);Vnum=np.diag([1,phase]);Wnum=R@Vnum@R.conj().T@Vnum
 assert abs(np.trace(W))<1e-12 and overlap<1e-12
 assert abs(np.trace(Wnum))<1e-10
 D=min(1,2*t*2e-6); q=.98739365;pi=q*(1-D)/(q*(1-D)+(1-q)*D)
 rows.append(dict(k=k,one_pulse_gT=t,total_gT=2*t,detuning_over_g=delta,rotation_rad=theta,chi=chi,trace_error=abs(np.trace(W)),pointer_overlap=overlap,block_reconstructed_trace_error=abs(np.trace(Wnum)),half_diamond_bound=D,sensitivity_lower=1-D,false_alarm_upper=D,posterior_joint_if_all_else_ideal=pi**10000))
out=dict(scope='closed RWA model; loss bound assumes ideal instantaneous auxiliary rotations and local phase corrections; not hardware calibration',rows=rows)
(P/'r10_composite_qnd.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(rows[0],indent=2))
