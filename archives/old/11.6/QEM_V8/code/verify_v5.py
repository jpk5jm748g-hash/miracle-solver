"""V5 analytic theorem cross-checks; synthetic only, no specimen measurements."""
from pathlib import Path
import json, csv, platform, sys, math
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import null_space
from scipy.stats import beta
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
root=Path(__file__).resolve().parents[1]; data=root/'data'; figs=root/'figures'
rng=np.random.default_rng(20261130); out={}
# Phase-erasure tester, one query: exact Kraus purification minimization.
# output basis ref, specimen, lost; input ref, specimen; order O,I.
eta=0.95; p=0.5
A=np.zeros((6,2),complex); A[0,0]=1; A[3,0]=np.sqrt(eta); A[5,1]=np.sqrt(1-eta)
B=np.zeros_like(A); B[3,0]=1j*np.sqrt(eta)
T=np.kron(np.eye(3),np.diag([1-p,p])); H=[np.diag([1,0]),np.diag([0,1]),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]])]
S=np.diag(np.sqrt(np.diag(T))); y=(S@B).ravel(); W=np.stack([(S@(-1j*A@h)).ravel() for h in H],axis=1)
Wreal=np.vstack([W.real,W.imag]); yr=np.r_[y.real,y.imag]; opt=np.linalg.lstsq(Wreal,-yr,rcond=None)[0]; f=4*np.linalg.norm(yr+Wreal@opt)**2
f_exact=4*Q(19,20)*Q(1,2)*Q(1,2)/(1-Q(1,20)*Q(1,2)); assert abs(f-float(f_exact))<1e-12
out['one_query']={'eta':eta,'occupancy':p,'qfi':f,'exact_fraction':str(f_exact),'least_squares_residual':abs(f-float(f_exact)),'cost':(1-eta)*p,'analytic_optimal_p_unconstrained':1/(1+np.sqrt(eta))}
# Explicit two-query lower and general upper via global input occupancy budget.
# parallel |Dicke number 1> and other distributions, exact risk over loss counts.
def risk(pi,eta):
    q=Q(0)
    for k in range(len(pi)):
        w=[pi[n]*math.comb(n,k)*(1-eta)**k*eta**(n-k) if n>=k else Q(0) for n in range(len(pi))]
        z=sum(w)
        if z:q+=sum(n*n*w[n] for n in range(len(w)))-sum(n*w[n] for n in range(len(w)))**2/z
    return 4*q
# N=2 budget 1; probabilities supported at n=0,2; at eta=19/20.
pi=[Q(1,2),Q(0),Q(1,2)]; ee=Q(19,20); low=risk(pi,ee)
# Universal finite-query generator norm bound F<=N^2 (purify with generator of range 1 each use); also damage bound 4 eta mu/(1-eta).
upper=min(Q(4),4*ee/(1-ee)); assert low<=upper
out['two_query_witness']={'eta':float(ee),'occupancy_budget':1,'lower_exact':str(low),'lower':float(low),'upper_exact':str(upper),'upper':float(upper),'not_adaptive_optimum':True}
# Zero connection gauge for phase-erasure, b = eta/(1-eta)^2 for loss cost.
a=eta/(1-eta); L=B-1j*A@np.diag([0,a]); K=[A[:,i].reshape(3,2) for i in range(2)]; LK=[L[:,i].reshape(3,2) for i in range(2)]
conn=sum(k.conj().T@l for k,l in zip(K,LK)); alpha=sum(l.conj().T@l for l in LK); cost=np.diag([0,1-eta]); b=eta/(1-eta)**2
assert np.linalg.norm(conn)<1e-12 and np.linalg.norm(alpha-b*cost)<1e-12
out['gauge']={'connection_norm':float(np.linalg.norm(conn)),'cost_certificate_residual':float(np.linalg.norm(alpha-b*cost)),'b':b}
# Sample damage effect tomography: d^2 input states, binomial data; C is synthetic.
d=4; Z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); U=np.linalg.qr(Z)[0]; C=U@np.diag([.04,.12,.30,.55])@U.conj().T
n=200000; a=.05; eps=np.sqrt(np.log(2*d*d/a)/(2*n)); rad=(1+2*np.sqrt(2)*(d-1))*eps
I=np.eye(d,dtype=complex); rows=[]
def probe(v,tag):
    prob=float((v.conj()@C@v).real); count=int(rng.binomial(n,prob)); rows.append((tag,n,count,prob));return count/n
est=np.zeros((d,d),complex)
for j in range(d):est[j,j]=probe(I[:,j],f'diag_{j}')
for j in range(d):
 for k in range(j+1,d):
    x=probe((I[:,j]+I[:,k])/np.sqrt(2),f'real_{j}_{k}'); y=probe((I[:,j]-1j*I[:,k])/np.sqrt(2),f'imag_{j}_{k}'); mid=(est[j,j]+est[k,k])/2
    est[j,k]=x-mid+1j*(y-mid); est[k,j]=est[j,k].conjugate()
err=np.linalg.norm(est-C,2); assert err<=rad
with (data/'v5_damage_counts.csv').open('w') as fcsv:
 w=csv.writer(fcsv);w.writerow(['probe','trials','synthetic_damage_events','true_model_probability']);w.writerows(rows)
out['damage_tomography']={'dimension':d,'trials_per_probe':n,'probes':d*d,'confidence':1-a,'entry_probability_radius':eps,'operator_radius':rad,'operator_error':err,'certified_min_eigenvalue_lower':float(np.linalg.eigvalsh(est)[0]-rad)}
# Energy-conserving excitation and delayed damage: total energy block rotation.
# (high,g),(low,e) with same energy; decay e -> damaged with probability r.
theta=.7;r=.3; R=np.array([[np.cos(theta),-1j*np.sin(theta)],[-1j*np.sin(theta),np.cos(theta)]])
q=abs(R[1,0])**2; probs=[1-q,q*(1-r),q*r]; assert abs(sum(probs)-1)<1e-14
out['energy_conserving_model']={'coupling_angle':theta,'excitation_probability':q,'conditional_irreversible_branch':r,'damage_probability':q*r,'unitary_error':float(np.linalg.norm(R.conj().T@R-np.eye(2)))}
# Exact two-layer coherent exit reconstruction with strong phases (no Born linearization).
d=9; x=np.arange(d); P=np.exp(2j*np.pi*x[:,None]*x[None,:]/d)/np.sqrt(d)
a1=np.exp(1j*rng.uniform(-2.8,2.8,d)); a2=np.exp(1j*rng.uniform(-2.8,2.8,d)); U=a2[:,None]*P*a1[None,:]
ints=np.array([abs(U+np.exp(1j*ph))**2 for ph in [0,np.pi/2,np.pi,3*np.pi/2]])
def decode(I):return (I[0]-I[2]+1j*(I[1]-I[3]))/4
noise_amp=1e-4; Un=decode(ints+rng.uniform(-noise_amp,noise_amp,ints.shape)); U0=decode(ints); assert np.max(abs(U0-U))<1e-14
R=Un/P; z=R/abs(R); b2=z[:,0]; b1=z[0,:]*np.conj(z[0,0]); true1=a1*np.conj(a1[0]); true2=a2*a1[0]
xi=np.sqrt(2)*noise_amp/2/np.min(abs(P)); e1=np.max(abs(b1-true1)); e2=np.max(abs(b2-true2)); assert e1<=4*xi and e2<=2*xi
# explicit exact slice-constant ambiguity
phase=.81; Ualt=(a2*np.exp(-1j*phase))[:,None]*P*(a1*np.exp(1j*phase))[None,:]
assert np.max(abs(Ualt-U))<1e-14
np.savez_compressed(data/'v5_two_layer.npz',P=P,U=U,intensities=ints,U_noisy=Un,a1=a1,a2=a2,recovered1=b1,recovered2=b2)
out['strong_exit']={'modes':d,'intensity_bound':noise_amp,'complex_exit_error':float(np.max(abs(Un-U))),'noiseless_exit_error':float(np.max(abs(U0-U))),'layer1_error':float(e1),'layer1_bound':float(4*xi),'layer2_error':float(e2),'layer2_bound':float(2*xi),'gauge_counterexample_error':float(np.max(abs(Ualt-U)))}
# Finite-band passive correction of known/uncertain instrument map.
def unitary(n):return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
d=9; Ahat=unitary(d)@np.diag(np.linspace(.995,.999,d))@unitary(d); s=float(np.linalg.svd(Ahat,compute_uv=False)[-1]); K=s*np.linalg.inv(Ahat); er=np.linalg.norm(K@Ahat-s*np.eye(d),2)
delta=1e-5; perturb=unitary(d)@np.diag(np.linspace(-delta,delta,d))@unitary(d); A=Ahat+perturb; eps=delta/s; m=35
R=K@A/s; M=np.eye(d,dtype=complex)
for j in range(m):M=R@M
err=np.linalg.norm(M-np.eye(d),2); bound=np.expm1(m*np.log1p(eps)); assert err<=bound and np.linalg.norm(K,2)<1+1e-12
out['wave_relay']={'modes':d,'passes':m,'smin':s,'corrector_norm':float(np.linalg.norm(K,2)),'ideal_identity_residual':float(er),'nominal_transmission':s**(2*m),'map_uncertainty':delta,'actual_relative_operator_error':float(err),'relative_error_bound':float(bound),'transmission_lower_bound':(s-delta)**(2*m),'smin_for_95percent_transmission':.95**(1/(2*m))}
# Exact conditional Poisson rate comparison (hypothetical, not experimental).
kA,kB=16,40; n=kA+kB; pLo=beta.ppf(.025,kA,kB+1);pHi=beta.ppf(.975,kA+1,kB)
out['rate_comparison']={'counts_A':kA,'counts_B':kB,'equal_exposure':True,'rate_ratio':kA/kB,'exact_95_CI':[float(pLo/(1-pLo)),float(pHi/(1-pHi))],'synthetic':True}
# Figure: correction tradeoff and inverse errors.
fig,ax=plt.subplots(figsize=(6.4,3.4)); svals=np.linspace(.97,1,400)
for m in [1,12,35,100]:ax.plot(svals,svals**(2*m),label=f'{m} crossings')
ax.axvline(.995,color='0.35',ls='--',lw=.9);ax.set(xlabel='Minimum singular value of the round-trip map',ylabel='Optimal uniform power transmission',ylim=(0,1.02));ax.grid(alpha=.22);ax.legend(frameon=False);fig.tight_layout();fig.savefig(figs/'v5_relay_tradeoff.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.2));ax.set(xlim=(0,10),ylim=(0,4));ax.axis('off')
boxes=[(0.2,2.1,2.0,'Specimen plane\nfinite-band modes'),(2.8,2.1,2.0,'Round-trip map $A$\nMaxwell optics'),(5.4,2.1,2.0,'Mode correction $K$\nSVD + loss ports'),(8.0,2.1,1.8,'Sample return\n$KA=sI$')]
for x0,y,w,t in boxes:
 ax.add_patch(FancyBboxPatch((x0,y),w,1.1,boxstyle='round,pad=.08',fc='#edf3f8',ec='#23465b',lw=1.2));ax.text(x0+w/2,y+.55,t,ha='center',va='center',fontsize=9)
for x0,x1 in [(2.2,2.8),(4.8,5.4),(7.4,8)]:ax.add_patch(FancyArrowPatch((x0,2.65),(x1,2.65),arrowstyle='-|>',mutation_scale=12,color='#23465b'))
ax.add_patch(FancyArrowPatch((8.9,2.08),(1.2,2.08),connectionstyle='arc3,rad=-.35',arrowstyle='-|>',mutation_scale=12,color='#23465b'));ax.text(5.1,.28,'Coherent loop; discarded modes are counted as optical loss',ha='center',fontsize=9);ax.text(6.4,3.55,'Calibration / energy-resolved mode basis',ha='center',fontsize=9);fig.tight_layout();fig.savefig(figs/'v5_corrector_architecture.pdf');plt.close(fig)
out['environment']={'python':sys.version.split()[0],'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'seed':20261130,'execution':'local Python; no external solver; all checks synthetic except explicitly cited literature metadata'}
(data/'verification_v5.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
