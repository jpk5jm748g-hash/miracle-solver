"""Separate neutral atom assembly reference: illustrative 3-level STIRAP, not NaCs fit.
Constant mixing-angle velocity permits exact matrix exponential in dark/bright frame.
"""
import json,numpy as np,math
from scipy.linalg import expm
from pathlib import Path
P=Path(__file__).resolve().parents[1]
# Basis D=cos(theta)a-sin(theta)g, B=sin(theta)a+cos(theta)g, e.
# Generator is -i H/hbar minus basis rotation. Ddot=-v B, Bdot=v D.
# d_D=-v*d_B; d_B=v*d_D-i*Omega/2*d_e; d_e=-i*Omega/2*d_B-(Gamma/2+i*Delta)*d_e.
Omega=2*math.pi*1e6;Gamma=2*math.pi*5e6;rows=[]
for T_us in [5,10,20,50,100,200,500,1000]:
    T=T_us*1e-6;v=math.pi/(2*T)
    for ratio in [.8,1,1.2]:
        for delta in [-.1,0,.1]:
            G=np.array([[0,-v,0],[v,0,-1j*Omega*ratio/2],[0,-1j*Omega*ratio/2,-Gamma/2-1j*delta*Omega]],complex)
            y=expm(G*T)@np.array([1.,0.,0.]); norm=float(np.vdot(y,y).real);p=abs(y[0])**2
            assert norm<=1+1e-9 and p<=norm+1e-10
            rows.append(dict(T_us=T_us,Omega_ratio=ratio,one_photon_detuning_ratio=delta,target_probability=float(p),loss=1-norm,other_survival=norm-p))
out=dict(Omega_rad_s=Omega,Gamma_per_s=Gamma,rows=rows,scope='Illustrative resonant two-photon three-level Hamiltonian with Markov sink, not NaCs/H2 ab initio dynamics; no direct counterdiabatic coupling assumed.')
(P/'data/v11_neutral.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
