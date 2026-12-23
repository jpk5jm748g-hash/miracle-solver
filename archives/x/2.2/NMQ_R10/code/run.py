"""Deterministic reference simulations. All Hamiltonians in units hbar=1.
No Gaussian approximation is used for the spin or finite-mode reservoir.
"""
from pathlib import Path
import csv, json, itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog, minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; D=R/'data'; G=R/'figures'
D.mkdir(exist_ok=True); G.mkdir(exist_ok=True)
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1.,-1.]).astype(complex)
P=[I,X,Y,Z]; rng=np.random.default_rng(2601126)
def write(name,head,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.writer(f); w.writerow(head); w.writerows(rows)
def plot(name,x,curves,xlab,ylab):
 fig,ax=plt.subplots(figsize=(6.2,3.25));
 for label,y in curves: ax.plot(x,y,label=label,lw=1.6)
 ax.set(xlabel=xlab,ylabel=ylab); ax.legend(fontsize=8); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(G/(name+'.pdf')); plt.close(fig)
def coh(omega,g,signs,T):
 dt=T/len(signs); q=np.hypot(omega,g); a=np.cos(q*dt/2); b=-1j*np.sin(q*dt/2)/q if q else -1j*dt/2
 up=I.copy(); um=I.copy()
 for s in signs:
  up=(a*I+b*(omega*X+s*g*Z))@up
  um=(a*I+b*(omega*X-s*g*Z))@um
 return np.trace(up@um.conj().T)/2
# A non-Gaussian quantum bath is a conserved classical label selecting a spin Hamiltonian.
omegas=np.array([0.,.65,1.4,2.5]); g=1.; true=np.array([.20,.35,.30,.15]); times=np.linspace(.3,12,40); shots=6000; alpha=.05
A=np.array([[(1+coh(o,g,[1],t).real)/2 for o in omegas] for t in times]); prob=A@true
counts=rng.binomial(shots,prob); p=counts/shots; eps=np.sqrt(np.log(2*len(times)/alpha)/(2*shots))
# constrained least squares for descriptive point estimate; confidence region does not depend on it.
res=minimize(lambda w: np.sum((A@w-p)**2),np.ones(len(true))/len(true),jac=lambda w:2*A.T@(A@w-p),bounds=[(0,1)]*len(true),constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(len(w))},method='SLSQP',options={'ftol':1e-14}); assert res.success
wfit=res.x; B=np.vstack([A,-A]); b=np.r_[p+eps,-p+eps]; ones=np.ones((1,len(true)))
def lp(f):
 r=linprog(f,A_ub=B,b_ub=b,A_eq=ones,b_eq=[1.],bounds=(0,None),method='highs'); assert r.success
 # Dual lower certificate: lambda<=0 and nu<=min(f-B^T lambda).
 lam=np.minimum(r.ineqlin.marginals,0); nu=np.min(f-B.T@lam)-1e-11; lower=b@lam+nu
 # repair any floating point violation using a strictly feasible point (true only for simulation)
 x=np.maximum(r.x,0); x/=x.sum(); slack=np.min(b-B@true); assert slack>0
 violation=max(0.,np.max(B@x-b)); mix=min(1.,(violation+1e-12)/(slack+violation)); x=(1-mix)*x+mix*true
 assert np.max(B@x-b)<1e-10
 upper=f@x
 assert lower<=upper+1e-9
 return lower,upper,x,lam,nu
lo=[]; hi=[]
for j in range(len(true)):
 f=np.eye(len(true))[j]; lo.append(lp(f)[0]); hi.append(-lp(-f)[0])
write('reconstruction.csv',['t','shots','plus_count','p_observed','p_true','p_fit','epsilon']+[f'p_component_{j}' for j in range(len(true))],[[t,shots,k,ph,pt,pf,eps,*row] for t,k,ph,pt,pf,row in zip(times,counts,p,prob,A@wfit,A)])
write('weights.csv',['omega','true_weight','fit_weight','lower_95_simultaneous','upper_95_simultaneous'],zip(omegas,true,wfit,lo,hi))
plot('reconstruction',times,[('truth',prob),('fit',A@wfit),('sample frequency',p)],'Time (dimensionless)','Ramsey + probability')
# Independent prediction grid, not used in fitting.
th=np.linspace(.1,13,131); Ah=np.array([[(1+coh(o,g,[1],t).real)/2 for o in omegas] for t in th]); held=Ah@wfit-Ah@true
write('prediction.csv',['t','p_true','p_fit','residual'],zip(th,Ah@true,Ah@wfit,held))
# Finite global robust control, ideal instantaneous pi pulses + tracked terminal frame.
T=8.; M=8; penalty=.004; schedules=[]; cert=[]
for tail in itertools.product((1,-1),repeat=M-1):
 s=(1,)+tail; n=sum(a!=b for a,b in zip(s,s[1:])); f=np.array([(1+coh(o,g,s,T).real)/2 for o in omegas]); l,u,x,lam,nu=lp(f)
 key=''.join('+' if z==1 else '-' for z in s); schedules.append((key,n,l,u,l-penalty*n,u-penalty*n,f@true,f@wfit)); cert.append([key,*f,*x,*lam,nu])
schedules.sort(key=lambda r:r[4],reverse=True); best=schedules[0]; global_upper=max(r[5] for r in schedules); gap=global_upper-best[4]
write('control.csv',['sequence','pulses','worst_fidelity_lower','worst_fidelity_upper','objective_lower','objective_upper','true_fidelity','fit_fidelity'],schedules)
write('control_certificates.csv',['sequence']+[f'F_{j}' for j in range(4)]+[f'w_{j}' for j in range(4)]+[f'lambda_{j}' for j in range(len(b))]+['nu'],cert)
pareto=[]
for n in range(M):
 r=max((r for r in schedules if r[1]<=n),key=lambda r:r[2]); pareto.append((n,r[0],r[2],r[6]))
write('pulse_budget.csv',['max_pulses','sequence','cert_lower_F','true_F'],pareto)
plot('control',np.arange(M),[('robust fidelity lower bound',[r[2] for r in pareto]),('true fidelity of selected sequence',[r[3] for r in pareto])],'Maximum number of ideal pulses','Entanglement fidelity')
# Equal-variance Gaussian vs two-point static environment, and exact transfer tensors.
t=np.linspace(0,12,481); c=np.cos(t); gaussian=np.exp(-t*t/2); echo=np.ones_like(t)
write('static_noise.csv',['t','binary_coherence','gaussian_coherence','echo_coherence'],zip(t,c,gaussian,echo))
plot('non_gaussian',t,[('binary bath',c),('Gaussian, same variance',gaussian),('binary Hahn echo',echo)],'Time','Real coherence')
# PTM maps diagonal for real dephasing; convolution reconstruction on sampled grid.
N=120; dt=.1; maps=np.array([np.diag([1,np.cos(j*dt),np.cos(j*dt),1]) for j in range(N+1)]); TT=np.zeros_like(maps)
for n in range(1,N+1): TT[n]=maps[n]-sum((TT[k]@maps[n-k] for k in range(1,n)),start=np.zeros((4,4)))
recon=np.zeros_like(maps); recon[0]=np.eye(4)
for n in range(1,N+1): recon[n]=sum((TT[k]@recon[n-k] for k in range(1,n+1)),start=np.zeros((4,4)))
write('transfer_tensors.csv',['n','t','T_II','T_XX','T_YY','T_ZZ','recon_max_error'],[[n,n*dt,*np.diag(TT[n]),np.max(np.abs(recon[n]-maps[n]))] for n in range(1,N+1)])
# Causal-break witness with same one-time marginals and different two-step history.
plus=(I+X)/2; phases=np.arange(4)*np.pi/2
rot=[expm(-1j*ph*Z/2) for ph in phases]
def traceX(a): return np.trace(X@a).real
def two_step(shared,op):
 pairs=[(j,j) for j in range(4)] if shared else list(itertools.product(range(4),repeat=2)); out=np.zeros((2,2),complex)
 for j,k in pairs:
  r=rot[j]@plus@rot[j].conj().T; r=op@r@op.conj().T; out+=rot[k]@r@rot[k].conj().T/len(pairs)
 return out
witness={str(shared):{'identity':traceX(two_step(shared,I)),'X_intervention':traceX(two_step(shared,X))} for shared in [True,False]}
# Full one-slot process tomography (fixed initial +, final Pauli expectations).
# 4 linearly independent input effects and output preparations span CP maps.
states=[(I+Z)/2,(I-Z)/2,(I+X)/2,(I+Y)/2]; design=[]; outcomes=[]
for E in states:
 for S in states:
  Mptm=np.array([[np.trace(a@S).real*np.trace(E@b).real/2 for b in P] for a in P]); design.append(Mptm.ravel()); out=np.zeros((2,2),complex)
  for U in rot:
   pre=U@plus@U.conj().T; out+=np.trace(E@pre)*U@S@U.conj().T/4
  outcomes.append([np.trace(a@out).real for a in P])
DD=np.array(design); OO=np.array(outcomes); W=np.linalg.solve(DD,OO)
write('process_tomography.csv',[f'M_{a}{b}' for a in range(4) for b in range(4)]+[f'output_{a}' for a in range(4)],[list(a)+list(b) for a,b in zip(DD,OO)])
write('process_coefficients.csv',['coordinate','I','X','Y','Z'],[[j,*v] for j,v in enumerate(W)])
ptmX=np.array([[np.trace(a@X@b@X).real/2 for b in P] for a in P]); predX=ptmX.ravel()@W
# Reservoir geometries: discrete periodic ring and cubic torus in one excitation sector.
def reservoir(shape):
 ks=np.array(list(itertools.product(*[2*np.pi*np.arange(n)/n for n in shape]))); en=2*np.sum(np.cos(ks),axis=1); v=.8/np.sqrt(len(en)); H=np.diag(np.r_[0.,en]); H[0,1:]=v; H[1:,0]=v; e,Q=np.linalg.eigh(H); z=np.abs(Q[0,:])**2; a=np.exp(-1j*np.outer(t,e))@z; return en,a,e,z
ring,ar,er,zr=reservoir((12,)); cube,ac,ec,zc=reservoir((4,4,4)); single=np.cos(.8*t)
write('reservoir.csv',['t','single_mode_population','ring_population','T3_population','ring_amplitude_real','ring_amplitude_imag','T3_amplitude_real','T3_amplitude_imag'],zip(t,np.abs(single)**2,np.abs(ar)**2,np.abs(ac)**2,ar.real,ar.imag,ac.real,ac.imag))
write('reservoir_modes.csv',['geometry','mode_index','frequency_offset'],[('ring',j,e) for j,e in enumerate(ring)]+[('T3',j,e) for j,e in enumerate(cube)])
plot('reservoir',t,[('single mode',abs(single)**2),('12-site ring',abs(ar)**2),('4x4x4 torus',abs(ac)**2)],'Time','Excited-state population')
# Independent full Hamiltonian channel cross-check for spin bath.
full=expm(-1j*(.65*np.kron(I,X)+g*np.kron(Z,Z))*1.37/2); rho=full@np.kron(plus,I/2)@full.conj().T; red=np.trace(rho.reshape(2,2,2,2),axis1=1,axis2=3); cross=abs(2*red[0,1]-coh(.65,g,[1],1.37))
# Choi positivity checked for sampled dephasing and amplitude damping using Kraus form.
def choi(kraus): return sum(np.outer(k.reshape(-1,order='F'),k.reshape(-1,order='F').conj()) for k in kraus)
minchoi=0.; maxTP=0.
for a in ar:
 q=max(0.,1-abs(a)**2); K=[np.diag([1.,a]),np.array([[0,np.sqrt(q)],[0,0]])]; minchoi=min(minchoi,np.linalg.eigvalsh(choi(K))[0]); maxTP=max(maxTP,np.max(abs(sum(k.conj().T@k for k in K)-I)))
# CP divisibility of dephasing fails at revival; BLP for equatorial pair.
blp=float(np.maximum(0,np.diff(abs(c))).sum())
summary={'seed':2601126,'shots_per_setting':shots,'settings':len(times),'total_shots':shots*len(times),'epsilon':eps,'design_sigma_min':float(np.linalg.svd(A,compute_uv=False)[-1]),'weights_true':true.tolist(),'weights_fit':wfit.tolist(),'weights_lower':lo,'weights_upper':hi,'max_heldout_error':float(np.max(abs(held))),'best_sequence':best[0],'best_pulses':best[1],'best_worst_F_lower':best[2],'best_worst_F_upper':best[3],'best_objective_lower':best[4],'global_objective_upper':global_upper,'numerical_global_gap':gap,'best_true_F':best[6],'best_fit_F':best[7],'no_control':next(r for r in schedules if r[0]=='++++++++'),'hahn':next(r for r in schedules if r[0]=='++++----'),'schedules':len(schedules),'pulse_penalty':penalty,'T':T,'process_witness':witness,'process_design_rank':int(np.linalg.matrix_rank(DD)),'process_X_prediction':predX.tolist(),'transfer_max_error':float(np.max(abs(recon-maps))),'spin_full_unitary_error':float(cross),'choi_min_eigenvalue':float(minchoi),'max_TP_error':float(maxTP),'sampled_BLP_equatorial':blp,'ring_max_population':float(max(abs(ar)**2)),'torus_max_population':float(max(abs(ac)**2))}
assert cross<1e-12 and np.max(abs(recon-maps))<1e-11 and abs(predX[1]-1)<1e-12 and minchoi>-1e-12 and maxTP<1e-12
(D/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary,indent=2))
