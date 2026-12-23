from pathlib import Path
import json,numpy as np
from scipy.linalg import expm
from scipy.constants import pi
from optimize_R50_one_port import setup
P=Path(__file__).resolve().parent
src=json.load(open(P/'ac_control_optimized.json'))
T=src['T_dimless']; u=np.array(src['control_nu_fraction']);dt=T/len(u)
res=[]
for N in (16,18,20,22,24,30):
 ns,H0,K,Hh,idx,Dp=setup(N); U=np.eye(N,dtype=complex)
 for z in u: U=expm(-1j*dt*(H0+K+z*Hh))@U
 w=np.eye(3,dtype=complex);x=np.zeros((3,3));x[1,2]=x[2,1]=1
 W=expm(-1j*pi/4*x); s=np.eye(N,dtype=complex)[:,idx]@W
 phase=np.angle(np.trace(W.conj().T@U[np.ix_(idx,idx)]))
 err=np.linalg.norm(U[:,idx]*np.exp(-1j*phase)-s,2)
 outside=np.linalg.norm(U[np.ix_([j for j in range(N) if j not in idx],idx)],2)
 vals={'N':N,'code_error':float(err),'leak':float(outside)}
 res.append(vals);print(vals,flush=True)
(P/'ac_n20_crossvalidation.json').write_text(json.dumps({'source_N':20,'results':res},indent=2))
