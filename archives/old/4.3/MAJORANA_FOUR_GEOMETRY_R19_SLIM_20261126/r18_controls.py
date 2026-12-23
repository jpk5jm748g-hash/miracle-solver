#!/usr/bin/env python3
"""Constructive parity-even collision bath and finite control benchmark."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,math
from pathlib import Path
import numpy as np
from scipy.linalg import expm,eigh
from scipy.constants import hbar,e
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex)
gam=[]
for j in range(3):
    for pa in (X,Y):
        m=np.array([[1]],complex)
        for k in range(3):m=np.kron(m,Z if k<j else pa if k==j else I)
        gam.append(m)
Id=np.eye(8);P=(-1j)**3*gam[0]@gam[1]@gam[2]@gam[3]@gam[4]@gam[5];A=1j*gam[4]@gam[5]
G=.0001;Gp=.00001;Ec=.01;hb=hbar/e*1e12;duration=50.
Pg=(Id-1j*gam[0]@gam[3])/2;Plog=Pg@(Id+P)/2
_,V=eigh(Plog);basis=V[:,-2:];_,uz=eigh(basis.conj().T@(1j*gam[1]@gam[2])@basis);psi=basis@uz@np.ones(2)/math.sqrt(2);rho0=np.outer(psi,psi.conj());target=expm(math.pi/4*gam[2]@gam[1])@psi
# Verify a physical parity-conserving system/fermion-ancilla interaction explicitly.
C=1j*np.kron(gam[0]@P,X);Ptotal=np.kron(P,Z);theta=.17
assert np.linalg.norm(C-C.conj().T)<1e-13 and np.linalg.norm(C@C-np.eye(16))<1e-13
assert np.linalg.norm(C@Ptotal-Ptotal@C)<1e-13
U=expm(-1j*theta*C);full=U@np.kron(rho0,np.diag([1,0]))@U.conj().T
red=np.trace(full.reshape(8,2,8,2),axis1=1,axis2=3)
expected=math.cos(theta)**2*rho0+math.sin(theta)**2*gam[0]@rho0@gam[0]
collision_res=float(np.linalg.norm(red-expected));assert collision_res<1e-13

def evolve(nstep=None):
    rho=rho0.copy();dur=duration/3;omega=math.pi/(2*dur)
    for u,w in [(3,1),(1,2),(2,3)]:
        gen=gam[w]@gam[u]/2;R=expm(math.pi/2*gen);H=.5j*Ec*gam[0]@gam[u]-1j*hb*omega*gen
        if nstep is None:
            L=-1j/hb*(np.kron(Id,H)-np.kron(H.T,Id))
            for g in gam:L+=G/6*(np.kron(g.conj(),g)-np.eye(64))
            L+=Gp*(np.kron(A.conj(),A)-np.eye(64))
            rho=(expm(dur*L)@rho.reshape(-1,order='F')).reshape((8,8),order='F')
        else:
            dt=dur/nstep;Uh=expm(-1j*dt*H/hb);p=math.sin(math.sqrt(G*dt/6))**2;p2=math.sin(math.sqrt(Gp*dt))**2
            for _ in range(nstep):
                rho=Uh@rho@Uh.conj().T
                for g in gam:rho=(1-p)*rho+p*g@rho@g
                rho=(1-p2)*rho+p2*A@rho@A
        rho=R@rho@R.conj().T
    return rho
exact=evolve();fid=float(np.vdot(target,exact@target).real);parity=float(np.trace(P@exact).real)
assert abs(parity-math.exp(-2*G*duration))<1e-10
r=hb*3*math.pi/(2*duration*Ec);eps=3*((1+math.pi/8)*r+r*r/2)
bound=math.exp(-(G+Gp)*duration)*max(0,1-eps**2);assert fid+1e-10>=bound
steps=[]
for n in (100,400,1600):
    rr=evolve(n);err=float(np.sum(abs(np.linalg.eigvalsh(rr-exact)))/2);steps.append(dict(steps_per_arc=n,trace_distance=err))
assert steps[-1]['trace_distance']<steps[0]['trace_distance']
# Gaussian finite-ring budget for a specified total onsite error, not raw disorder.
from fractions import Fraction as F
p_lower=1-2400*math.exp(-18);gap=F(9449,500000)-F(6,1000)-F(10,1000);assert gap>0
out=dict(scope='explicit ancilla collision bath; stipulated bath rate inputs, not a measured device',parity_conserving_collision_residual=collision_res,control_gap_meV=Ec,time_ns=duration,target_fidelity=fid,target_fidelity_lower=bound,parity_expectation=parity,collision_convergence=steps,Gaussian_finite_ring=dict(N=1200,sigma_meV=.001,epsilon_meV=.006,other_norm_budget_meV=.010,probability_lower=p_lower,gap_lower_meV=float(gap)))
Path(__file__).with_name('r18_controls_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS',json.dumps(out,indent=2))
