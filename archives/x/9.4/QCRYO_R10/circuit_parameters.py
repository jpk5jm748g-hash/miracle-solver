#!/usr/bin/env python3
"""Charge-basis transmon and first-order circuit synthesis; not a foundry layout."""
import numpy as np, json
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import root
from pathlib import Path
h=6.62607015e-34; e=1.602176634e-19; phi=h/(2*e); fq=5e9; fr=6.5e9; Z=50

def levels(x,n=30):
    ec,ej=x; return eigh_tridiagonal(4*ec*np.arange(-n,n+1,dtype=float)**2,np.full(2*n,-ej/2),select='i',select_range=(0,3))[0]
def residual(x):
    E=levels(x); return [E[1]-E[0]-5,E[2]-2*E[1]+E[0]+.25]
s=root(residual,[.22,15.]); assert s.success and max(abs(np.array(residual(s.x))))<1e-9
ec,ej=s.x; cq=e**2/(2*h*ec*1e9); lj=(phi/(2*np.pi))**2/(h*ej*1e9); cr=1/(2*np.pi*fr*Z); lr=Z/(2*np.pi*fr); cc=2*.125/np.sqrt(5*6.5)*np.sqrt(cq*cr)
# small-coupling, parallel-resonator port capacitance from conductance Re(Y) approx Z (w C)^2
# kappa = G/C for parallel resonator, valid at weak coupling
cp=np.sqrt((2*np.pi*8e6)*cr/Z)/(2*np.pi*fr)
# External drive coupling in harmonic approximation using target radiative rate.
cd=np.sqrt((2*np.pi*100)*cq/Z)/(2*np.pi*fq)
res=dict(EC_GHz=ec,EJ_GHz=ej,EJ_over_EC=ej/ec,Cq_fF=cq*1e15,LJ_nH=lj*1e9,Cr_pF=cr*1e12,Lr_nH=lr*1e9,Cqr_fF=cc*1e15,Cport_fF=cp*1e15,Cdrive_fF=cd*1e15,cutoff_diff_GHz=float(max(abs(levels(s.x,30)-levels(s.x,40)))),target_residual_GHz=max(abs(np.array(residual(s.x)))) )
Path(__file__).with_name('circuit_parameters.json').write_text(json.dumps(res,indent=2)); print(res)
# Direct two-port nodal solution of the linearized circuit; positive capacitances.
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
f=np.linspace(4e9,8e9,20001); w=2*np.pi*f; Cq0=cq-cc-cd; Cr0=cr-cc-cp
assert min(Cq0,Cr0)>0
Y=np.zeros((len(f),4,4),complex)
for i,j,c in [(0,2,cd),(1,3,cp),(2,3,cc)]:
    yy=1j*w*c; Y[:,i,i]+=yy; Y[:,j,j]+=yy; Y[:,i,j]-=yy; Y[:,j,i]-=yy
Y[:,2,2]+=1j*w*Cq0+1/(1j*w*lj); Y[:,3,3]+=1j*w*Cr0+1/(1j*w*lr)
P=Y[:,:2,:2]-Y[:,:2,2:]@np.linalg.solve(Y[:,2:,2:],Y[:,2:,:2]); I=np.eye(2); S=np.linalg.solve(I+Z*P,I-Z*P)
err=float(np.max(np.abs(np.swapaxes(S.conj(),1,2)@S-I))); assert err<1e-8
res.update(Cq_ground_fF=Cq0*1e15,Cr_ground_pF=Cr0*1e12,linear_network_unitarity_residual=err)
Path(__file__).with_name('circuit_parameters.json').write_text(json.dumps(res,indent=2))
plt.figure(figsize=(6.5,3.2)); plt.plot(f/1e9,20*np.log10(np.maximum(abs(S[:,1,0]),1e-15)),label='S21'); plt.plot(f/1e9,20*np.log10(np.maximum(abs(S[:,1,1]),1e-15)),label='S22'); plt.xlabel('Frequency (GHz)'); plt.ylabel('Magnitude (dB)'); plt.ylim(-130,2); plt.legend(); plt.grid(alpha=.2); plt.tight_layout(); plt.savefig(Path(__file__).parent/'figures'/'circuit_ac.pdf'); plt.close()
