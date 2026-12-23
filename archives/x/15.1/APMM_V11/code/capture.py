#!/usr/bin/env python3
"""Coherent trap-assisted association in the computed radial BO model.
The coordinate-dependent harmonic trap is an idealized external actuator.
Crank-Nicolson propagation on a finite Dirichlet interval; no apparatus claim.
"""
from pathlib import Path
import json,csv
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.interpolate import PchipInterpolator
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'
EH=27.211386245988; HBAR=.6582119569; MU=1836.15267343/2; AUFS=HBAR/EH
raw=np.genfromtxt(D/'bo_curve_refined.csv',delimiter=',',names=True); V=PchipInterpolator(raw['R_bohr'],raw['E_Eh'])
Rstart=5.; Rend=1.411635; k0=.30

def smooth(x): return x*x*x*(10+x*(-15+6*x))
def dsmooth(x): return 30*x*x*(1-x)*(1-x)
def control(s):
    if s<.75:
        z=s/.75; return Rstart+(Rend-Rstart)*smooth(z),k0,(Rend-Rstart)*dsmooth(z)/.75,0.
    z=(s-.75)/.25; return Rend,k0*(1-smooth(z)),0.,-k0*dsmooth(z)/.25

def simulate(N,T,dt,trajectory=False):
    r=np.linspace(.45,12,N+2)[1:-1]; dx=r[1]-r[0]; kin=1/(2*MU*dx**2); off=np.full(N-1,-kin); base=2*kin+V(r)+1 # constant reference shift
    def eig(c,k):return eigh_tridiagonal(base+.5*k*(r-c)**2,off,select='i',select_range=(0,1))
    initial,ivec=eig(Rstart,k0); target,tvec=eig(Rend,0.); psi=ivec[:,0].astype(complex); goal=tvec[:,0]
    gap=min((lambda e:e[1]-e[0])(eig(*control(s)[:2])[0]) for s in np.linspace(0,1,61))
    def expect(d,p):return float((np.vdot(p,d*p)+2*np.vdot(p[:-1],off*p[1:]).real).real)
    def wdot(s,p):
        c,k,dc,dk=control(s); return float(np.dot(abs(p)**2,.5*dk*(r-c)**2-k*(r-c)*dc))
    nstep=int(np.ceil(T/dt)); h=T/nstep/AUFS; b=np.zeros((3,N),complex); b[0,1:]=.5j*h*off; b[2,:-1]=.5j*h*off
    w=0.; prev=wdot(0,psi); traj=[]; normerr=0.
    for j in range(nstep):
        c,k,_,_=control((j+.5)/nstep); d=base+.5*k*(r-c)**2; b[1]=1+.5j*h*d
        rhs=(1-.5j*h*d)*psi; rhs[:-1]-=.5j*h*off*psi[1:]; rhs[1:]-=.5j*h*off*psi[:-1]
        psi=solve_banded((1,1),b,rhs,check_finite=False)
        curr=wdot((j+1)/nstep,psi); w+=(prev+curr)/(2*nstep); prev=curr
        if (j+1)%max(1,nstep//400)==0 or j==nstep-1:
            normerr=max(normerr,abs(np.vdot(psi,psi).real-1)); traj.append(dict(t_fs=(j+1)*T/nstep,mean_R_bohr=np.dot(abs(psi)**2,r),target_population=abs(np.vdot(goal,psi))**2,work_eV=w*EH))
    end=expect(base,psi); delta=(end-initial[0])*EH; row=dict(N=N,T_fs=T,dt_fs=T/nstep,F_ground=abs(np.vdot(goal,psi))**2,mean_R_bohr=np.dot(abs(psi)**2,r),energy_change_eV=delta,work_eV=w*EH,work_ledger_residual_eV=abs(delta-w*EH),energy_fidelity_lower=max(0.,1-(end-target[0])/(target[1]-target[0])),norm_error=normerr,sampled_min_gap_eV=gap*EH,initial_R_bohr=np.dot(abs(ivec[:,0])**2,r))
    assert normerr<1e-8 and row["F_ground"]+1e-8>=row["energy_fidelity_lower"]
    return row,traj
rows=[]
for N,T,dt in [(600,20,.04),(600,50,.04),(600,100,.04),(600,200,.04),(1200,200,.02),(1200,400,.02),(2400,400,.01)]:
    row,traj=simulate(N,T,dt); rows.append(row); print(row,flush=True)
assert rows[-1]['work_ledger_residual_eV']<.005
for file,rr in [('capture.csv',rows),('capture_trajectory.csv',traj)]:
    with (D/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0])); w.writeheader();w.writerows(rr)
(D/'capture.json').write_text(json.dumps(rows,indent=2,default=float)+'\n')
plt.figure(figsize=(6,3.4)); plt.plot([q['t_fs'] for q in traj],[q['mean_R_bohr'] for q in traj],label='mean separation'); plt.plot([q['t_fs'] for q in traj],[control(q['t_fs']/rows[-1]['T_fs'])[0] for q in traj],'--',label='trap center'); plt.xlabel('Time (fs)');plt.ylabel('Distance (bohr)');plt.legend();plt.tight_layout();plt.savefig(F/'capture.pdf');plt.close()
