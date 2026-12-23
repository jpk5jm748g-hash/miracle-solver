#!/usr/bin/env python3
"""V2 independent numerical checks; all instrument/specimen inputs synthetic unless noted."""
from pathlib import Path
import json,csv,itertools
import numpy as np
from scipy.constants import c,e,m_e,h
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; G=ROOT/'figures'
rng=np.random.default_rng(271126); out={}
def table(name,header,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.writer(f); w.writerow(header); w.writerows(rows)
def save(name):
 plt.savefig(G/(name+'.pdf'),bbox_inches='tight'); plt.close()
# Event-resolved channel; loss flags + surviving dephased events, fixed cost.
# Coherent sample amplitude sqrt(eta), all other events carry orthogonal record.
# In the conservative accessible channel every other sample event is discarded.
# The physical ledger is independently retained; includes optically lost clean electrons.
eta=.92; events=np.array([.035,.015,.02,.01]); costs=np.array([1.,2.,0.,.4]); assert abs(eta+sum(events)-1)<1e-15
C=float(events@costs); P=np.diag([0.,1.]);
# Coherent Stinespring blocks: K0, then loss Kraus with distinguishable flags.
K0=np.array([[1,0],[0,np.sqrt(eta)],[0,0]],complex)
Ks=[K0]; dKs=[1j*np.sqrt(eta)*np.array([[0,0],[0,1],[0,0]],complex)]
for w in events:
 K=np.array([[0,0],[0,0],[0,np.sqrt(w)]],complex); Ks.append(K); dKs.append(-1j*eta/(1-eta)*K)
beta=sum(K.conj().T@dK for K,dK in zip(Ks,dKs)); A=sum(dK.conj().T@dK for dK in dKs)
assert np.linalg.norm(beta)<1e-14 and np.linalg.norm(A-eta/(1-eta)*P)<1e-14
out['event_certificate']={'probabilities':[eta,*events.tolist()],'costs':[0,*costs.tolist()],'cost_per_crossing':C,'connection_residual':float(np.linalg.norm(beta)),'QFI_per_cost_upper':4*eta/((1-eta)*C)}
# A two-state specimen memory with a loss-triggered state change. Check exact history FI
# for independent balanced path probes, quadrature detector and retained loss record.
N=8; etas=[.92,.70]; cs=[.04,.12]; p=.5; hist=[(0,1.,0.,0.)]
for j in range(N):
 nxt=[]
 for state,w,score,dc in hist:
  z=etas[state]; q=1-p+p*z; pr=[q/2,q/2,1-q]; slopes=[np.sqrt(p*(1-p)*z),-np.sqrt(p*(1-p)*z),0.]
  for i in range(3): nxt.append((1 if i==2 else state,w*pr[i],score+slopes[i]/pr[i],dc+p*cs[state]))
 hist=nxt
fi=sum(w*score**2 for s,w,score,dc in hist); meanC=sum(w*dc for s,w,score,dc in hist); b=max(4*z/((1-z)*cc) for z,cc in zip(etas,cs)); assert fi<=b*meanC+1e-10
out['memory_history']={'uses':N,'history_count':len(hist),'probability_sum':sum(w for s,w,score,dc in hist),'FI':fi,'expected_cost':meanC,'upper':b*meanC}
# Joint phase and attenuation FI; surviving normalized qubit, independent flags.
p=.4; eta=.88; m=5; s=eta**m; q=1-p+p*s; ds=m*eta**(m-1); u=p*s/q; du=p*(1-p)*ds/q**2
B=p*p*ds*ds/(q*(1-q)); gphi=4*m*m*u*(1-u); geta=du*du/(u*(1-u)); Gq=np.diag([gphi,geta]); root=np.diag(np.sqrt(np.diag(Gq)))
psi=np.array([np.sqrt(1-u),np.sqrt(u)],complex); dphi=np.array([0,1j*m*np.sqrt(u)]); deta=du*np.array([-1/(2*np.sqrt(1-u)),1/(2*np.sqrt(u))]); dsvec=[dphi,deta]; errs=[]
for _ in range(100):
 v=rng.normal(size=2)+1j*rng.normal(size=2);v/=np.linalg.norm(v); w=np.array([-v[1].conj(),v[0].conj()]); J=np.zeros((2,2))
 for v1 in [v,w]:
  amp=np.vdot(v1,psi); pr=abs(amp)**2; dp=np.array([2*np.real(amp.conj()*np.vdot(v1,z)) for z in dsvec]);J+=np.outer(dp,dp)/pr
 errs.append(abs(np.trace(np.linalg.solve(Gq,J))-1))
assert max(errs)<1e-12
out['joint_FI']={'p':p,'eta':eta,'m':m,'flag_eta_FI':B,'survivor_weight':q,'surviving_QFI_diagonal':[gphi,geta],'max_trace_identity_error':max(errs)}
# Global sparse atomic recovery from exact Fourier moments. Repeated x coordinates intentional.
coords=np.array([[.13,.27,.38],[.13,.67,.79],[.61,.27,.19],[.83,.74,.38]])
weights=np.array([1.1,2.,.8,1.5]); S=len(weights); z=np.exp(2j*np.pi*coords)
idx=np.array(list(itertools.product(range(S),repeat=3))); modes=np.array(list(itertools.product(range(-S,S+1),repeat=3))); width=.035
# complex moments with known periodic Gaussian kernel, then deconvolve
mom=np.exp(2j*np.pi*modes@coords.T)@weights; kernel=np.exp(-2*np.pi**2*width**2*np.sum(modes*modes,axis=1)); obs=kernel*mom
lookup={tuple(k):v for k,v in zip(modes,obs/kernel)}
def moment(k):return lookup[tuple(k)]
delta=idx[:,None,:]-idx[None,:,:]; H=np.array([[moment(k) for k in row] for row in delta]); X=[np.array([[moment(k+np.eye(3,dtype=int)[j]) for k in row] for row in delta]) for j in range(3)]
vals,U=eigh(H); L=U[:,-S:]/np.sqrt(vals[-S:]); Y=[L.conj().T@x@L for x in X]
# Simultaneous Hermitian diagonalization: use deterministic linear combo of real/imag.
J=sum((j+1)*((y+y.conj().T)/2)+(.371+j*.113)*((y-y.conj().T)/(2j)) for j,y in enumerate(Y)); _,W=eigh(J)
recovered=np.mod(np.angle(np.array([np.diag(W.conj().T@y@W) for y in Y]).T)/(2*np.pi),1.)
V=np.exp(2j*np.pi*modes@recovered.T); wr=np.linalg.lstsq(V,mom,rcond=None)[0].real
from scipy.optimize import linear_sum_assignment
err=np.abs(recovered[:,None,:]-coords[None,:,:]);err=np.minimum(err,1-err); rows,cols=linear_sum_assignment(np.linalg.norm(err,axis=2)); ce=float(err[rows,cols].max()); we=float(abs(wr[rows]-weights[cols]).max()); assert ce<1e-11 and we<1e-10
# Complete rational-direction Fourier coverage on T^3
from math import gcd
views=set()
for kx,ky,kz in modes:
 if kx==ky==0: views.add((1,0,0)); continue
 g=gcd(int(abs(kx)),int(abs(ky))); a,b=int(ky//g),int(-kx//g)
 if a<0 or (a==0 and b<0):a,b=-a,-b
 views.add((a,b,0))
coverage=np.any(modes@np.array(sorted(views)).T==0,axis=1); assert np.all(coverage)
np.savez_compressed(D/'v2_atomic_moments.npz',coords=coords,weights=weights,modes=modes,observations=obs,kernel=kernel,reconstructed=recovered,recovered_weights=wr,views=np.array(sorted(views)))
out['atomic_recovery']={'atoms':S,'moments':len(modes),'views':len(views),'coverage_fraction':float(coverage.mean()),'coordinate_max_error_fractional':ce,'weight_max_error':we,'moment_rank':int(np.sum(vals>1e-8)),'smallest_positive_eigenvalue':float(vals[-S]),'minimum_kernel':float(kernel.min()),'commutator_max':float(max(np.linalg.norm(a@b-b@a) for a,b in itertools.product(Y,repeat=2)))}
fig=plt.figure(figsize=(6.8,3.2));ax=fig.add_subplot(121,projection='3d');ax.scatter(*coords.T,c=weights,s=85,marker='o',label='True');ax.scatter(*recovered.T,facecolors='none',edgecolors='black',s=150,marker='o',label='Recovered');ax.set(xlim=(0,1),ylim=(0,1),zlim=(0,1),xlabel='x/L',ylabel='y/L',zlabel='z/L');ax.legend(fontsize=7);ax2=fig.add_subplot(122);vs=np.array(sorted(views));ax2.quiver(np.zeros(len(vs)),np.zeros(len(vs)),vs[:,0],vs[:,1],angles='xy',scale_units='xy',scale=1);ax2.set(xlim=(-.5,4.5),ylim=(-4.5,4.5),xlabel='direction x',ylabel='direction y',title='Rational projection directions');ax2.set_aspect('equal');fig.tight_layout();save('v2_atomic')
# Optics: exact analytic trace conditions for two identical half-cells.
l=.05; R=.05; Lb=np.pi*R
# -4l² ab+4l(a+b)-2=1; (2Lb*l+4l²)ab+(Lb+4l)(a+b)+2=sqrt(2)
Psum=np.linalg.solve([[-4*l*l,4*l],[2*Lb*l+4*l*l,Lb+4*l]],[3,np.sqrt(2)-2]); prod,summ=Psum; a,b=sorted(np.roots([1,-summ,prod]),reverse=True)
Dr=lambda d:np.array([[1.,d],[0,1.]])
Q=lambda q:np.array([[1.,0],[-q,1.]])
Sfun=lambda sign:Dr(l)@Q(sign*b)@Dr(2*l)@Q(sign*a)@Dr(l)
Mx=-Sfun(1); My=Dr(Lb)@Sfun(-1)
Mhalf=np.eye(5); Mhalf[:2,:2]=Mx; Mhalf[2:4,2:4]=My; Mhalf[:2,4]=[2*R,0.]; Mturn=Mhalf@Mhalf; M12=np.linalg.matrix_power(Mturn,12)
assert max(abs(np.trace(Mx)-1),abs(np.trace(My)-np.sqrt(2)))<1e-12 and np.linalg.norm(M12-np.eye(5))<1e-10
K=200e3*e; rigidity=np.sqrt(K*(K+2*m_e*c*c))/(e*c)
# periodic dispersion of half-cell, invariant positive covariance (Twiss)
Dper=np.linalg.solve(np.eye(2)-Mx,[2*R,0.]);tw=[]
for M in [Mx,My]:
 si=np.sign(M[0,1])*np.sqrt(1-(np.trace(M)/2)**2);beta=M[0,1]/si;alpha=(M[0,0]-M[1,1])/(2*si);gam=(1+alpha*alpha)/beta; sig=np.array([[beta,-alpha],[-alpha,gam]]);assert np.linalg.eigvalsh(sig).min()>0 and np.linalg.norm(M@sig@M.T-sig)<1e-10;tw.append([beta,alpha,gam])
out['lattice']={'q1_per_m':float(a),'q2_per_m':float(b),'integrated_gradient_T':[float(a*rigidity),float(b*rigidity)],'half_trace':[float(np.trace(Mx)),float(np.trace(My))],'periodic_dispersion_m_rad':Dper.tolist(),'twiss':tw,'12_turn_identity_residual':float(np.linalg.norm(M12-np.eye(5))),'half_matrix':Mhalf.tolist()}
# Dimensioned optics schematic (no fringe/longitudinal optics)
fig,ax=plt.subplots(figsize=(7.1,3.7));ax.set_aspect('equal');ax.axis('off');ax.set(xlim=(-70,270),ylim=(-94,94))
for y in [50,-50]: ax.plot([0,200],[y,y],color='#173f59',lw=2)
ax.add_patch(Arc((0,0),100,100,theta1=90,theta2=270,color='#287c75',lw=2));ax.add_patch(Arc((200,0),100,100,theta1=-90,theta2=90,color='#287c75',lw=2))
for y,positions in [(50,[(50,'Q1'),(150,'Q2')]),(-50,[(150,'Q1'),(50,'Q2')])]:
 for x,t in positions:ax.plot([x,x],[y-9,y+9],color='#a34b24',lw=3);ax.text(x,y+14*np.sign(y),t,ha='center',va='center')
ax.annotate('',(120,50),(80,50),arrowprops={'arrowstyle':'->'});ax.annotate('',(80,-50),(120,-50),arrowprops={'arrowstyle':'->'});ax.text(100,0,f'200 keV  |  B = {rigidity/R*1e3:.3f} mT\nQ1 = {a:.5f} m$^{{-1}}$; Q2 = {b:.5f} m$^{{-1}}$\n12-turn transverse + dispersion recurrence',ha='center',va='center');ax.text(100,83,'200 mm straights | 50 mm sector radius',ha='center');ax.text(100,-86,'Hard-edge / thin-lens first order only; longitudinal phase not matched.',ha='center',fontsize=8);fig.tight_layout();save('v2_matched_lattice')
# Robust finite-horizon design. Independent boxes; worst FI uses low survival, worst cost high survival.
# p optimized analytically. Units: cost events per electron crossing (synthetic); N=1000, budget=10.
N=1000; budget=10.; mmax=120; gamma=.995; sd=.015; ss=.003
scenarios=[('crystalline analogue',.965,.98,.002,.004),('semiconductor analogue',.93,.96,.006,.010),('biological analogue',.85,.91,.018,.030)]
result=[]; restricted=[]; allrows=[]
for label,elo,ehi,clo,chi in scenarios:
 vals=[]
 for m in range(1,mmax+1):
  r=gamma**m; s=(elo*gamma)**m; t=ehi*gamma; visibility=np.exp(-.5*(m*sd**2+m*m*ss**2)); xsum=np.sum(t**np.arange(m)); cap=min(1,budget/(N*chi*xsum)); popt=min(cap,np.sqrt(r)/(np.sqrt(r)+np.sqrt(s))); f=N*4*m*m*popt*(1-popt)*r*s*visibility**2/((1-popt)*r+popt*s); cost=N*popt*chi*xsum; vals.append((f,m,popt,cost));allrows.append([label,m,popt,f,cost])
 best=max(vals); result.append([label,*best,vals[0][0],best[0]/vals[0][0]]); restricted.append([label,*max(x for x in vals if x[1]==1 or x[1]%12==0)])
 assert best[3]<=budget+1e-10
out['robust_design']={'injected':N,'cost_budget':budget,'mmax':mmax,'optical_survival':gamma,'jitter_independent_rad':sd,'jitter_static_rad':ss,'rows':result,'recurrence_only_rows':restricted,'scenario_intervals':scenarios}
table('v2_robust_catalogue.csv',['synthetic_class','passes','p','worst_FI','worst_cost'],allrows)
fig,ax=plt.subplots(figsize=(6.7,3.1))
for label,*_ in scenarios:
 arr=np.array([x[1:] for x in allrows if x[0]==label]);ax.plot(arr[:,0],arr[:,2],label=label)
ax.set(xlabel='Passes',ylabel='Worst-case total phase FI',title='Robust design, synthetic channel intervals');ax.legend(fontsize=8);fig.tight_layout();save('v2_robust')
# Published graphene threshold fit used only in stationary-free-nucleus threshold illustration.
from scipy.constants import physical_constants
from scipy.optimize import brentq
amu=physical_constants['atomic mass constant'][0]; mass=12*amu; A=m_e*c*c; B=mass*c*c
def recoil(k):
 K=k*1000*e; return 2*B*K*(K+2*A)/((A+B)**2+2*B*K)/e
out['graphene_kinematic_reference']={'published_fit_eV':21.14,'stationary_threshold_keV':brentq(lambda k:recoil(k)-21.14,60,200),'recoil_80keV_eV':recoil(80),'recoil_100keV_eV':recoil(100),'warning':'Stationary free nucleus only; no actual damage cross section predicted.'}
# Finite-dimensional Hermitian scattering and splitting bound.
from scipy.linalg import expm
# Degenerate energy-conserving pair: incoming electron plus ground target,
# lower-energy electron plus excited target. Angle g*t = arccos(sqrt(eta)).
eta_m=.92; angle=np.arccos(np.sqrt(eta_m)); phi=.37
U=expm(1j*phi*np.eye(2)-1j*angle*np.array([[0,1],[1,0]])); state=U[:,0]
assert abs(abs(state[0])**2-eta_m)<1e-14
out['two_level_scattering']={'survival':float(abs(state[0])**2),'excitation':float(abs(state[1])**2),'unitary_residual':float(np.linalg.norm(U.conj().T@U-np.eye(2)))}
# Use a fixed periodic Fourier Galerkin matrix, not a continuum assertion.
n=16; k=np.fft.fftfreq(n)*n; F=np.fft.fft(np.eye(n),axis=0,norm='ortho'); H0=F.conj().T@np.diag(.03*k*k)@F; V0=np.diag(.14*np.cos(2*np.pi*np.arange(n)/n)+.1*np.sin(4*np.pi*np.arange(n)/n)); A=-1j*H0; B=-1j*V0
comm=lambda A,B:A@B-B@A
norm=lambda A:np.linalg.norm(A,2)
coef=norm(comm(A,comm(A,B)))/24+norm(comm(B,comm(A,B)))/12
errs=[]
for nstep in [1,2,4,8,16]:
 hstep=1/nstep; Ustep=expm(hstep*A/2)@expm(hstep*B)@expm(hstep*A/2); Uapprox=np.linalg.matrix_power(Ustep,nstep); err=norm(Uapprox-expm(A+B)); bound=nstep*hstep**3*coef; assert err<=bound+1e-13; errs.append([nstep,err,bound])
out['splitting_certificate']={'matrix_dimension':n,'commutator_coefficient':float(coef),'rows':errs}
(D/'verification_v2.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
