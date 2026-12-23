#!/usr/bin/env python3
"""Reproduce model calculations, not experimental data or interval certificates."""
from pathlib import Path
import json, math, csv
import numpy as np
from scipy.linalg import solve_continuous_lyapunov, eigvals, expm
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
hbar=1.054571817e-34; kB=1.380649e-23
m=4*math.pi/3*(50e-9)**3*2200
Om=2*math.pi*1e5; kap=2*math.pi*2e4; G=2*math.pi*2e3; gam=1e-5; T=300.
xz=math.sqrt(hbar/(2*m*Om)); nth=1/math.expm1(hbar*Om/(kB*T))
# Separate illustrative symmetric momentum-kick channel (not a Mie calculation).
R=1e5; q=2*math.pi*hbar/1064e-9; Dp=R*q*q/6; h=Dp/(m*hbar*Om)
Delta=-math.sqrt(Om**2+(kap/2)**2)
Am=G**2*kap/((kap/2)**2+(Delta+Om)**2)
Ap=G**2*kap/((kap/2)**2+(Delta-Om)**2)
nlim=(math.sqrt(1+(kap/(2*Om))**2)-1)/2
nrate=(gam*nth+h+Ap)/(gam+Am-Ap)
# H/hbar=-Delta*a^dag a+Om*b^dag b-2G X_a X_b; [X,P]=i.
A=np.array([[-kap/2,-Delta,0,0],[Delta,-kap/2,2*G,0],[0,0,-gam/2,Om],[2*G,0,-Om,-gam/2]])
D=np.diag([kap/2,kap/2,gam*(nth+.5),gam*(nth+.5)+2*h])
V=solve_continuous_lyapunov(A,-D); V=(V+V.T)/2
J=np.kron(np.eye(2),np.array([[0,1],[-1,0]]))
res=np.linalg.norm(A@V+V@A.T+D,ord='fro')/np.linalg.norm(D,ord='fro')
cp=np.linalg.eigvalsh(D-1j*(A@J+J@A.T)/2).min()
unc=np.linalg.eigvalsh(V+1j*J/2).min()
assert max(eigvals(A).real)<0 and res<1e-9 and unc>=-1e-10 and cp>=-1e-8
nexact=(np.trace(V[2:,2:])-1)/2
num=minimize_scalar(lambda d: ((kap/2)**2+(d+Om)**2)/(-4*d*Om),bounds=(-2*Om,-.5*Om),method='bounded')
assert abs(num.fun-nlim)<1e-10
# Exact angular decoherence and quartic remainder, fixed |q| isotropic.
ds=np.geomspace(1e-12,1e-5,240); u=q*ds/hbar
# stable small-u evaluation
L=np.where(u<.03,u*u/6-u**4/120+u**6/5040,1-np.sinc(u/np.pi))
rate=R*L; quad_rate=R*u*u/6
assert np.all(rate>=0) and np.all(rate<=quad_rate*(1+1e-10))
assert np.all(quad_rate-rate<=R*u**4/120+1e-9)
# finite bath example: S(t)=sigma^2 exp(-|t|/tau), exact filter integral
sigma=2e-21; tau=.02; d=1e-8; t=.03
E=(d*sigma/hbar)**2*(tau*t-tau*tau*(-math.expm1(-t/tau)))
Eint=(d*sigma/hbar)**2*quad(lambda z:(t-z)*math.exp(-z/tau),0,t,epsabs=1e-14)[0]
assert abs(E-Eint)<1e-12*max(1,E)
# passive multimode dark mode removal: exact spectral check
H=np.diag([0.,1.,2.]); C=np.array([[1.],[1.],[1.]])
Apas=-1j*H-C@C.T/2
Adark=-C@C.T/2
assert max(eigvals(Apas).real)<0 and abs(max(eigvals(Adark).real))<1e-12
# finite time Gramian identity; passive channel noise integral = I-e^At e^A†t
s=0.9; W=np.eye(3)-expm(Apas*s)@expm(Apas.conj().T*s)
assert np.linalg.eigvalsh(W).min()>0
# static dephasing model: exact information-rate optimum for a given separation
sep=10e-9; g=R*(1-np.sinc(q*sep/(np.pi*hbar)))
topt=1/(2*g); Fper=m*m*sep*sep*topt*math.exp(-2*g*topt)/hbar**2
Lambda=Dp/hbar**2; Fdiff=m*m/(2*math.e*hbar*hbar*Lambda)
assert abs(2*g*topt-1)<1e-12
# Finite photon/position window Taylor bound tested at sample points.
L0=.01; r=100e-9; w0=2*math.pi*299792458/1064e-9
xx=np.linspace(-r,r,101); z=xx/L0
err=w0*z*z/(1+z); bound=w0*(r/L0)**2/(1-r/L0)
assert max(abs(err))<=bound*(1+1e-12)
# Ornstein-Uhlenbeck and finite mode covariance are numerical checks, not proof substitutes.
results=dict(mass_kg=m,Omega_rad_s=Om,kappa_rad_s=kap,G_rad_s=G,gamma_s_inv=gam,temperature_K=T,x_zpf_m=xz,n_thermal=nth,assumed_kick_rate_s_inv=R,kick_q_kg_m_s=q,momentum_diffusion_kg2_m2_s3=Dp,recoil_heating_quanta_s=h,optimal_detuning_rad_s=Delta,sideband_floor=nlim,cooling_rate_s_inv=Am-Ap,occupation_rate_model=nrate,occupation_full_linear_covariance=nexact,mechanical_gaussian_purity=1/(2*np.sqrt(np.linalg.det(V[2:,2:]))),max_drift_eigenvalue_real_s_inv=float(max(eigvals(A).real)),relative_lyapunov_residual=res,min_CP_eigenvalue=float(cp),min_uncertainty_eigenvalue=float(unc),OU_exponent=E,OU_quadrature_exponent=Eint,passive_gap=float(-max(eigvals(Apas).real)),gramian_min_eigenvalue=float(np.linalg.eigvalsh(W).min()),static_branch_separation_m=sep,static_branch_kick_dephasing_rate_s_inv=g,static_branch_kick_only_1e_time_s=1/g,static_branch_information_rate_optimum_s=topt,kick_only_acceleration_Fisher_per_second=Fper,diffusive_acceleration_Fisher_per_second=Fdiff,all_assertions_passed=True)
(P/'results.json').write_text(json.dumps(results,indent=2)+'\n')
with (P/'decoherence.csv').open('w') as f:
 w=csv.writer(f); w.writerow(['separation_m','exact_rate_per_s','quadratic_rate_per_s']);w.writerows(zip(ds,rate,quad_rate))
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22})
fig,ax=plt.subplots(figsize=(6.1,3.1)); ax.loglog(ds*1e9,rate,label='Exact isotropic kicks');ax.loglog(ds*1e9,quad_rate,'--',label='Diffusion approximation');ax.set(xlabel='Branch separation (nm)',ylabel='Dephasing rate (1/s)');ax.legend();fig.tight_layout();fig.savefig(P/'decoherence.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.1)); z=np.linspace(.001,4,400);ax.plot(z,z*np.exp(1-z));ax.axvline(1,ls='--');ax.set(xlabel=r'Dimensionless interrogation time $2\Gamma t$',ylabel='Normalized Fisher information rate',ylim=(0,1.05));fig.tight_layout();fig.savefig(P/'fisher.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.1)); r=np.geomspace(.005,4,200);ax.loglog(r,(np.sqrt(1+(r/2)**2)-1)/2,label='Exact weak-coupling optimum');ax.loglog(r,r*r/16,'--',label='Resolved-sideband approximation');ax.set(xlabel=r'$\kappa/\Omega_m$',ylabel='Optical bath occupation');ax.legend();fig.tight_layout();fig.savefig(P/'cooling.pdf');plt.close(fig)
print(json.dumps(results,indent=2))
