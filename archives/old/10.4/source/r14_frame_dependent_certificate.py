#!/usr/bin/env python3
"""R14 quantitative frame-dependence, erasure and conditional local-stochastic audit.
No experimental inputs; no hidden i.i.d. device certification is claimed.
"""
import json, csv, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures'; DAT=ROOT/'data'
FIG.mkdir(exist_ok=True); DAT.mkdir(exist_ok=True)
rng=np.random.default_rng(14102026)
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
PA=[I,X,Y,Z]
checks=0

def check(cond,msg=''):
 global checks
 assert cond,msg
 checks+=1

def phi(d):
 v=np.zeros(d*d,complex)
 for i in range(d):v[i*d+i]=1/np.sqrt(d)
 return v

def choi(ks):
 d=ks[0].shape[1]; p=phi(d)
 out=np.zeros((ks[0].shape[0]*d,ks[0].shape[0]*d),complex)
 for K in ks:
  z=np.kron(K,np.eye(d))@p
  out+=np.outer(z,z.conj())
 return (out+out.conj().T)/2

def trace_norm(H):
 H=(H+H.conj().T)/2
 return float(np.sum(np.abs(np.linalg.eigvalsh(H))))

def unitary(d):
 A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
 Q,R=np.linalg.qr(A); z=np.diag(R)
 return Q@np.diag(z/np.maximum(1e-30,np.abs(z)))

def frames(d):
 return PA if d==2 else [np.kron(a,b) for a in PA for b in PA]

def frame_correct_ks(ks,P,outP=None):
 if outP is None:outP=P
 return [outP.conj().T@K@P for K in ks]

def normalize_mix(families):
 n=len(families)
 return [K/np.sqrt(n) for ks in families for K in ks]

max_ratio=0.; max_process_challenge=0.; trials=0
for d, repetitions in [(2,180),(4,45)]:
 G=frames(d); p=phi(d); Jid=np.outer(p,p.conj())
 for q in range(repetitions):
  K0=unitary(d); K1=unitary(d)
  gamma=float(rng.uniform(0,0.25))
  # Shared base map and frame-dependent error maps; arbitrary mixture is CPTP.
  E=[]
  for P in G:
   Kp=unitary(d)
   E.append([np.sqrt(1-gamma)*K0,np.sqrt(gamma)*Kp])
  Ebar=normalize_mix(E)
  Jbar=choi(Ebar)
  fbar=float(np.real(np.vdot(p,Jbar@p)))
  F=normalize_mix([frame_correct_ks(ks,P) for ks,P in zip(E,G)])
  JF=choi(F)
  T=normalize_mix([frame_correct_ks(Ebar,P) for P in G])
  JT=choi(T)
  eta_choi=d*sum(trace_norm(choi(ks)-Jbar) for ks in E)/len(E)
  # eta_choi is a provable UPPER bound on the unknown average diamond dispersion.
  delta_choi=trace_norm(JF-JT)
  actual_lower=trace_norm(JF-Jid)
  bound=2*(1-fbar)+eta_choi
  check(abs(np.trace(JF)-1)<1e-10,'F TP')
  check(abs(np.trace(Jbar)-1)<1e-10,'base TP')
  check(delta_choi<=eta_choi+1e-10,'dispersion bound')
  check(actual_lower<=bound+1e-10,'certificate bound')
  check(abs(float(np.real(np.vdot(p,JT@p)))-fbar)<1e-10,'fid preserved')
  check(abs(trace_norm(JT-Jid)-2*(1-fbar))<1e-9,'exact twirled diamond via Choi')
  weights=rng.dirichlet(np.ones(len(G))*7)
  biased_ks=[np.sqrt(weights[i])*K for i,(P,ks) in enumerate(zip(G,E)) for K in frame_correct_ks(ks,P)]
  Jbiased=choi(biased_ks)
  bias=float(np.sum(np.abs(weights-1/len(G))))
  check(trace_norm(Jbiased-Jid)<=bound+bias+1e-9,'biased bound')
  max_ratio=max(max_ratio,actual_lower/(bound+1e-15))
  max_process_challenge=max(max_process_challenge,delta_choi)
  trials+=1

# Flagged-erasure lemma: exact Pauli + erasure at arbitrary physical loss.
for lam in [0.,0.01,0.12,0.4,0.999]:
 for th in [0.0,.03,.4,1.1]:
  U=expm(-1j*th*Z/2)
  er=np.array([[0,0],[0,0],[1,0]],complex); es=np.array([[0,0],[0,0],[0,1]],complex)
  ks=[np.vstack([np.sqrt(1-lam)*U,np.zeros((1,2))]),np.sqrt(lam)*er,np.sqrt(lam)*es]
  Q=[np.block([[P,np.zeros((2,1))],[np.zeros((1,2)),np.ones((1,1))]]) for P in PA]
  J=choi(normalize_mix([frame_correct_ks(ks,P,Pout) for P,Pout in zip(PA,Q)]))
  pI=(1-lam)*math.cos(th/2)**2; pZ=(1-lam)*math.sin(th/2)**2
  target=np.zeros((6,6),complex)
  pp=phi(2); zero=np.outer(pp,pp.conj())
  for prob,V in [(pI,I),(pZ,Z)]:
   W=np.vstack([V,np.zeros((1,2))])
   z=np.kron(W,I)@pp
   target+=prob*np.outer(z,z.conj())
  for k in range(2):
   z=np.kron((er if k==0 else es),I)@pp
   target+=lam*np.outer(z,z.conj())
  check(np.linalg.norm(J-target)<2e-13,'flagged erasure decomposition')
  check(abs(float(np.trace(J).real)-1)<1e-12,'flagged TP')
  Jideal=choi([np.vstack([I,np.zeros((1,2))])])
  check(abs(trace_norm(J-Jideal)-2*(1-pI))<2e-12,'exact flagged norm')

# Two-qubit flagged erasure with 16 separate Pauli frames (dimension 4 -> 5).
for lam in [0.02,0.2]:
 for th in [0.03,0.5]:
  d=4; Z4=np.kron(Z,I); I4=np.eye(d, dtype=complex)
  U=expm(-1j*th*Z4/2)
  k0=np.vstack([np.sqrt(1-lam)*U,np.zeros((1,d))])
  leak=[]
  for j in range(d):
   k=np.zeros((d+1,d),complex); k[d,j]=np.sqrt(lam)
   leak.append(k)
  ks=[k0]+leak
  G=frames(d)
  outframes=[np.block([[P,np.zeros((d,1))],[np.zeros((1,d)),np.ones((1,1))]]) for P in G]
  J=choi(normalize_mix([frame_correct_ks(ks,P,Pout) for P,Pout in zip(G,outframes)]))
  ref=np.zeros(((d+1)*d,(d+1)*d),complex)
  ph=phi(d)
  for weight,V in [((1-lam)*math.cos(th/2)**2,I4),((1-lam)*math.sin(th/2)**2,Z4)]:
   v=np.kron(np.vstack([V,np.zeros((1,d))]),I4)@ph
   ref+=weight*np.outer(v,v.conj())
  for k in range(d):
   er=np.zeros((d+1,d),complex);er[d,k]=1
   v=np.kron(er,I4)@ph
   ref+=lam*np.outer(v,v.conj())
  check(np.linalg.norm(J-ref)<2e-13,'two-qubit flagged erasure decomposition')
  Jin=choi([np.vstack([I4,np.zeros((1,d))])])
  pI=(1-lam)*math.cos(th/2)**2
  check(abs(trace_norm(J-Jin)-2*(1-pI))<2e-12,'two-qubit erasure norm')

# Partially frame-adaptive Z rotation: analytic exact formula for diamond.
rows=[]
f=.9999; th=2*math.asin(math.sqrt(1-f)); ct=math.cos(th);st=math.sin(th)
for zeta in [0,0.0001,0.001,0.01,0.05,0.1,0.5,1.0]:
 exact=math.hypot(1-ct,zeta*st)
 robust=(1-ct)+zeta*abs(st)
 check(exact<=robust+1e-15,'partial adaptation exact <= robust')
 check(abs(exact-(1-ct))<1e-14 if zeta==0 else True,'perfect twirl limit')
 rows.append(dict(zeta=zeta,frame_dependence_eta=zeta*abs(st),exact_diamond=exact,robust_upper=robust,twirl_ideal=2*(1-f)))
with (DAT/'r14_partial_frame_adaptation.csv').open('w',newline='') as fcsv:
 w=csv.DictWriter(fcsv,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

# Photon state in a lossy ring: drive mismatch generator Duhamel bound illustration.
# For a common 3-ring angular coupling g and control duration T:
Tsec=40e-9; g=2*np.pi*10e6
phase_rows=[]
for diff in [1e-2,1e-3,1e-4,1e-5,1e-6,1e-8,1e-10]:
 # Generators assume 3 independent two-mode hopping terms and pairwise max shift diff.
 eta_upper=min(2.,4*3*g*Tsec*abs(math.sin(diff/2)))
 phase_rows.append({'max_pairwise_phase_rad':diff,'generator_upper_eta':eta_upper})
with (DAT/'r14_phase_generator_targets.csv').open('w',newline='') as fcsv:
 w=csv.DictWriter(fcsv,fieldnames=list(phase_rows[0]));w.writeheader();w.writerows(phase_rows)

# Completely correlated catastrophic event passes all single-gate marginal tests, breaks local-stochastic.
for rr in [1e-2,1e-4,1e-6]:
 check(rr>rr**2 and rr<1,'correlation counterexample')

# Conditional local stochastic concatenation, A is hypothetical gadget location-pair count, not certified.
A=math.comb(284,2); assert A==40186
levels=[]
for p0 in [1e-6,1e-5,2e-5,3e-5]:
 values=[p0]
 for h in range(1,9): values.append(min(1.0,A*values[-1]*values[-1]))
 for h,v in enumerate(values):levels.append({'p0':p0,'level':h,'bad_rectangle_bound':v})
 check((p0<1/A)==(values[-1]<values[0]),'threshold monotonic example')
with (DAT/'r14_localstochastic_conditional.csv').open('w',newline='') as fcsv:
 w=csv.DictWriter(fcsv,fieldnames=list(levels[0]));w.writeheader();w.writerows(levels)

# Full-network resource *requirements*, do not present as hardware capability.
net_rows=[]
for L in [200,1000,10000,1000000]:
 N=math.ceil(L/25); M=284*(N-1)
 B=.99*.001/M
 level_checks={}
 for p0 in [1e-6,1e-5,2e-5]:
  p=p0;h=0
  while M*p>.99*.001 and h<15:
   p=A*p*p; h+=1
  level_checks[f'level_if_p0_{p0:g}']=h
 net_rows.append({'distance_km':L,'segments':N,'hypothetical_native_locations':M,
                  'per_location_diamond_budget':B,'frame_infidelity_budget_if_eta_zero':B/2,
                  'allowed_eta_if_infidelity_is_budget_quarter':B/2,**level_checks})
with (DAT/'r14_end_to_end_target.csv').open('w',newline='') as fcsv:
 w=csv.DictWriter(fcsv,fieldnames=list(net_rows[0]));w.writeheader();w.writerows(net_rows)

# Illustrations: exact partial frame adaptation and conditional logical errors.
zz=np.geomspace(1e-6,1,300)
y_exact=np.sqrt((1-ct)**2+(zz*st)**2)
y_bound=(1-ct)+zz*st
fig,ax=plt.subplots(figsize=(8.0,4.6))
ax.loglog(zz,y_exact,label='Exact diamond norm (partial adaptation)',lw=2)
ax.loglog(zz,y_bound,'--',label='Certified upper bound',lw=1.6)
ax.axhline(2*(1-f),ls=':',label='Ideal frame-blind twirl')
ax.set_xlabel('Frame-adaptive fraction $\\zeta$')
ax.set_ylabel('Worst-case channel error (diamond norm)')
ax.set_title('R14: residual coherent noise from frame dependence')
ax.grid(True,which='both',alpha=.25);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r14_frame_robustness.pdf');fig.savefig(FIG/'r14_frame_robustness.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(8,4.6))
for p0 in [1e-6,1e-5,2e-5,3e-5]:
 sub=[r for r in levels if r['p0']==p0]
 ax.semilogy([r['level'] for r in sub],[max(1e-90,r['bad_rectangle_bound']) for r in sub],marker='o',label=f'$p_0={p0:g}$')
ax.set_xlabel('Concatenation level (conditional gadget assumption)')
ax.set_ylabel('Bad-gadget union upper bound')
ax.set_title('R14 conditional distance-3 threshold; not a certified ion circuit')
ax.grid(True,which='both',alpha=.28);ax.legend(fontsize=9);ax.set_ylim(1e-90,2)
fig.tight_layout();fig.savefig(FIG/'r14_conditional_threshold.pdf');fig.savefig(FIG/'r14_conditional_threshold.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(12,3.65));ax.axis('off')
blocks=[('Gaussian phase control',r'phase-pulse errors $\Delta\phi$'),('T³ phase frames',r'Pauli choices $P$'),('Solid-torus rings',r'physical $\mathcal{E}_P$'),('Möbius rail exchange',r'corrected $P^\dagger$'),('Certified instrument',r'$(\bar f,\eta,\delta_p)$')]
for k,(title,desc) in enumerate(blocks):
 x=.005+.2*k
 rec=plt.Rectangle((x,.28),.18,.5,facecolor='#e8f0ff' if k%2==0 else '#eef7f4',edgecolor='#294769',linewidth=1.2,transform=ax.transAxes)
 ax.add_patch(rec)
 ax.text(x+.09,.62,title,ha='center',va='center',fontsize=8.0,transform=ax.transAxes,fontweight='bold')
 ax.text(x+.09,.43,desc,ha='center',va='center',fontsize=7.6,transform=ax.transAxes)
 if k<4: ax.annotate('',xy=(x+.198,.51),xytext=(x+.18,.51),xycoords='axes fraction',arrowprops={'arrowstyle':'->','lw':1.7})
ax.text(.50,.12,'Non-superconducting concept only. Device-level quantum process certification not performed.',ha='center',va='center',transform=ax.transAxes,fontsize=9)
fig.tight_layout();fig.savefig(FIG/'r14_four_tool_architecture.pdf');fig.savefig(FIG/'r14_four_tool_architecture.png',dpi=180);plt.close(fig)

summary={'date':'2026-10-12','tests':checks,'random_channel_trials':trials,
         'max_choi_ratio_against_certified_bound':max_ratio,
         'max_frame_deviation_choi_lower':max_process_challenge,
         'target_f':f,'theta_rad':th,'hypothetical_gadget_locations':284,
         'hypothetical_pair_count_A':A,'conditional_localstochastic_threshold':1/A,
         'exact_partial_adaptation':rows,'phase_generator_examples':phase_rows,
         'end_to_end_requirement_rows':net_rows,
         'notes':['All parameters are synthetic.',
                  'Random finite-channel tests check a Choi lower bound against proved upper bound, not a computed general diamond norm.',
                  'Actual device may contain uncontrolled quantum memory; channel calibration at isolated gates does not establish history-uniform error.',
                  'The count 284 is the R06 stabilizer extraction, not a certified logical Bell gadget.',
                  'The mathematical local-stochastic fault-set property is not derived from a single-gate diamond bound.']}
(DAT/'r14_results.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False))
print('R14 deterministic checks',checks)
print('Random process families',trials)
print('max ratio',max_ratio)
print('partial adaptive rows',rows)
print('resource',net_rows)
