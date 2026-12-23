"""V2: band minimax, finite-energy channel and independent master-equation checks.
Rates in MHz (angular rates divided by 2pi); dimensionless time for master equation.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1]; old=json.loads((P/'data/results.json').read_text())
a=10.; b=.0005; z=.99; g=a/np.sqrt(2); nb=old['bath_occupation']; eta=old['external_eta']; N=old['output_noise']
def ent(n):
 n=max(0.,n); return (np.log1p(n)+n*np.log1p(1/n))/np.log(2) if n else 0.
def qbounds(e,n,E):
 A=E+.5; B=e*E+n+.5; c2=e*E*(E+1); d=np.sqrt(max(0,(A+B)**2-4*c2)); v1=(d+A-B)/2; v2=(d-A+B)/2
 lo=max(0,ent(B-.5)-ent(v1-.5)-ent(v2-.5)); lam=e/(1+n); U=max(0,ent(lam*E)-ent((1-lam)*E))
 return lo,U

def fbound(e,n,E): return (e/(1+n)**2)**E/(1+n)
def direct(w,j): return z*z*4*a*a*j*j/((a*a+j*j-w*w)**2+4*a*a*w*w)
def worst(W,j): return min(direct(0,j),direct(W,j))
def optimum(W): return np.sqrt(a*a+W*W/2)
rows=[]
for W in [1.,5.,10.,20.]:
 j=optimum(W); t=worst(W,j); res=minimize_scalar(lambda x:-worst(W,x),bounds=(.01*a,10*a),method='bounded',options={'xatol':1e-10}); assert abs(t+res.fun)<1e-8
 assert np.min(direct(np.linspace(-W,W,5001),j))>=t-1e-13
 rows.append(dict(halfband_MHz=W,direct_coupling_MHz=j,worst_external_eta=t,worst_ideal_eta=t/z**2,worst_F_E1=fbound(t,t*(1-z)/z*nb,1),pump_photons_g0_100kHz=(j/.1)**2))
# Loop response across frequency; all bath inputs included.
L=np.array([[np.sqrt(2*a*z),np.sqrt(2*a*(1-z)),0,0,0],[0,0,np.sqrt(2*a*z),np.sqrt(2*a*(1-z)),0],[0,0,0,0,np.sqrt(2*b)]])
H=np.array([[0,1j*a,g],[-1j*a,0,g],[g,g,0]]); M=L@L.T/2+1j*H
w=np.linspace(-30,30,2401); S=np.array([np.eye(5)-L.T@np.linalg.solve(M-1j*x*np.eye(3),L) for x in w]); e=abs(S[:,2,0])**2; d=(a-1j*w)**2+a*a; D=d*(b-1j*w)+2*(a-1j*w)*g*g
exact=4*a*a*z*z*abs(a*(b-1j*w)+g*g)**2/abs(D)**2; mech=4*a*b*z*g*g*w*w/abs(D)**2
err=max(np.max(abs(e-exact)),np.max(abs(abs(S[:,2,4])**2-mech))); assert err<1e-12
# Uniform direct tolerance box; absolute rates in MHz. Detunings <=0.1, j +/-1%, a +/-1%, escape >=0.985.
# triangle bound via perturbation of determinant from nominal. No sampling used for bound.
W=5.; j=optimum(W); da=.1; dd=.1; dj=.01*j; amin=a-da; zl=.985
# |D-D0| <= 2 (da+dd) sqrt(a²+W²)+(da+dd)^2+2 j dj+dj²
E_D=2*(da+dd)*np.hypot(a,W)+(da+dd)**2+2*j*dj+dj*dj
Dmax=a*a+j*j # minimax endpoints equal
rob=4*amin*amin*zl*zl*(j-dj)**2/(Dmax+E_D)**2
# Tight-ish uniform active perturbation of chain (no claim for EO loop).
H0=np.array([[0,0,g],[0,0,g],[g,g,0]],float); K=np.diag([a,a,b]); A0=K+1j*H0; Om=5000.; Bnorm=np.linalg.norm(H0,2)
# Global analytic singular-value bound: bright block at b=0 has
# |det|^2/(Frobenius norm)^2 = a^2*(1-x+x^2)/(3+2*x) >= a^2/6.
# The dark block has sigma>=a; b is a rank-one perturbation.
sigma=a/np.sqrt(6)-b; dglobal=Om-Bnorm; delta=Bnorm**2/dglobal; assert sigma>delta>0
# Same analytic bound applies on the local band; no grid needed.
sb=sigma; dl=2*Om-10-Bnorm; de=Bnorm**2/dl; Lnorm=np.sqrt(2*a); Lo=np.sqrt(2*a*z)
normal=Lo*Lnorm*de/(sb*(sb-de)); vnorm=Lo*Lnorm*Bnorm/(dl*(sb-de)); vnoise=(1+nb)*vnorm**2
# Independent Lindblad density-matrix time evolution, vacuum+one excitation basis.
H4=np.zeros((4,4),complex); H4[1:,1:]=H0/a; Id=np.eye(4); Li=-1j*(np.kron(Id,H4)-np.kron(H4.T,Id))
for idx,rate in enumerate([2,2,2*b/a],1):
 C=np.zeros((4,4),complex); C[0,idx]=np.sqrt(rate); Q=C.conj().T@C; Li+=np.kron(C.conj(),C)-.5*(np.kron(Id,Q)+np.kron(Q.T,Id))
rho=np.zeros((4,4),complex);rho[1,1]=1; ts=np.linspace(0,15,301); R=expm_multiply(Li,rho.flatten(order='F'),start=0,stop=15,num=len(ts)); R=np.array([r.reshape((4,4),order='F') for r in R]); ref=np.array([abs(expm(-A0/a*t)[:,0])**2 for t in ts]); mr=float(np.max(abs(R[:,1:,1:].diagonal(axis1=1,axis2=2)-ref))); trace=float(np.max(abs(np.trace(R,axis1=1,axis2=2)-1))); assert mr<1e-10 and trace<1e-10
# Independent thermal-loss Fock test in exact fixed-total-number beam splitter blocks.
nth=N/(1-eta); theta=np.arccos(np.sqrt(eta)); rr=nth/(1+nth); fid=0.; cutoff=14
for k in range(cutoff):
 t=k+1; gen=np.zeros((t+1,t+1));
 for n in range(t):
  h=np.sqrt((n+1)*(t-n));gen[n+1,n]=h;gen[n,n+1]=-h
 U=expm(theta*gen);fid+=(1-rr)*rr**k*abs(U[1,1])**2
assert abs(fid-old['one_photon_fidelity'])<=rr**cutoff+1e-12
# Finite-energy coherent information, capacity and uniform fidelity.
cap=[dict(E=E,lower=qbounds(eta,N,E)[0],upper=qbounds(eta,N,E)[1],fidelity_lower=fbound(eta,N,E),diamond_upper=2*np.sqrt(1-fbound(eta,N,E))) for E in [.1,1,10,100]]
twist=eta-N; twist_upper=max(0,np.log2(twist/(1-twist)))
# For finite band matched modes: N_f <= eta_peak * r_noise, E-bound with eta_min.
for r in rows:
 r['worst_F_E1']=fbound(r['worst_external_eta'],z*z*(1-z)/z*nb,1)
# Power requirements, pump on resonance, weak signal; illustrative shared linewidth.
from scipy.constants import h,c
fo=c/1550e-9; fp=fo-5e9; kap=2*np.pi*20e6
pump=[]
for g0 in [1e3,1e4,1e5,1e6]:
 j=optimum(5)*1e6; npump=(j/g0)**2; pin=h*fp*kap*npump/(4*z); pabs=h*fp*kap*npump*(1-z); pump.append(dict(g0_Hz=g0,photons=npump,chip_W=pin,intrinsic_W=pabs,reversible_wall_W_if_all_cold=pabs*2999))
g0_min_100nW=optimum(5)*1e6*np.sqrt(h*fp*kap*(1-z)/1e-7)
# Switched capture, closed-port swap, release: common intrinsic decay k_i.
# Rates in MHz/2pi; convert time to seconds for physical duration.
js=10.; tau=np.pi/(2*js); ki=.2; swap=expm((-ki/2*np.eye(2)-1j*np.array([[0,js],[js,0]]))*tau)
assert abs(abs(swap[1,0])**2-np.exp(-ki*tau))<1e-14
switched=dict(swap_time_ns=tau/(2*np.pi)*1000,ideal_eta=1.,nominal_eta=z*z*np.exp(-ki*tau),capture_99p99_duration_ns=-np.log(1e-4)/(2*a*2*np.pi)*1000)
res=dict(switched_converter=switched,g0_min_for_100nW_Hz=g0_min_100nW,direct_minimax=rows,direct_10MHz_band_tolerance_eta_lower=rob,loop_closed_form_max_error=float(err),active_global_sigma_lower_MHz=float(sigma),active_global_schur_bound_MHz=float(delta),active_band_sigma_lower_MHz=float(sb),active_band_normal_amplitude_error_upper=float(normal),active_band_conjugate_noise_upper=float(vnoise),finite_energy_capacity=cap,twisted_capacity_upper=float(twist_upper),independent_master_equation_max_error=mr,trace_error=trace,independent_fock_fidelity=float(fid),thermal_tail_upper=rr**cutoff,pump_requirements=pump)
(P/'data/results_v2.json').write_text(json.dumps(res,indent=2)+'\n')
fig,axs=plt.subplots(2,1,figsize=(6.6,6.0),sharex=True,layout='constrained'); axs[0].plot(w,direct(w,a),label='Direct, center matched');axs[0].plot(w,direct(w,optimum(5)),label='Direct, 10 MHz minimax');axs[0].plot(w,e,label='Interference loop');axs[0].axvspan(-5,5,alpha=.12);axs[0].set_ylabel('External conversion');axs[0].legend(loc='lower center',fontsize=8);axs[0].grid(alpha=.25);axs[1].plot(w,mech*nb/e,label='Loop mechanical input noise');axs[1].axhline((1-z)/z*nb,ls='--',label='Terminal input noise (all three)');axs[1].set_xlabel('Detuning (MHz)');axs[1].set_ylabel('Photons / mode');axs[1].legend(fontsize=8);axs[1].grid(alpha=.25);fig.savefig(P/'figures/band_minimax.pdf');plt.close(fig)
print(json.dumps(res,indent=2))
