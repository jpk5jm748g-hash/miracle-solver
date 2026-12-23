"""Three-mode bus: exact RWA recurrence, lumped circuit synthesis, finite-level non-RWA diagnostic."""
import numpy as np, json, csv
from scipy.constants import e,h,hbar
from scipy.linalg import eigh
from scipy.optimize import root,brentq
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data'; DESIGN=ROOT/'design'
T=60e-9; m,k=21,20; f0=5e9
# C matrix uses physical positive ground caps and two coupling capacitors. Symmetric transmons.
Cs=e*e/(2*h*0.2e9); Cb=100e-15
# local transmon charge Hamiltonian, frequencies in Hz; symmetric charge basis n_g=0.
def transmon(ec,ej,N):
 n=np.arange(-N,N+1); H=np.diag(4*ec*n*n)-ej/2*(np.eye(2*N+1,k=1)+np.eye(2*N+1,k=-1)); vals,V=eigh(H); Q=V.T@np.diag(2*e*n)@V
 return vals-vals[0],Q

def local(Ci,N=24):
 ec=e*e*Ci/(2*h); ej=brentq(lambda j:transmon(ec,j,N)[0][1]-f0,5e9,40e9,xtol=1e-4); es,Q=transmon(ec,ej,N)
 return ec,ej,es,Q

def params(c_ff,d_mhz,N=24):
 c=c_ff*1e-15; fbus=f0+d_mhz*1e6; C=np.array([[Cs,0,-c],[0,Cs,-c],[-c,-c,Cb]])
 inv=np.linalg.inv(C); ec,ej,es,Q=local(inv[0,0],N); qb=np.sqrt(hbar*2*np.pi*fbus/(2*inv[2,2])); j=abs(inv[0,2]*Q[0,1]*qb/h); r=inv[0,1]*abs(Q[0,1])**2/h
 return C,inv,ec,ej,es,Q,qb,j,r,fbus

def fun(x):
 *_,j,r,fb=params(*x); d=fb-f0
 return [(np.sqrt((d-r)**2+8*j*j)-m/T)/1e6,(d+3*r-k/T)/1e6]
sol=root(fun,[1.5,332]); assert sol.success and max(abs(np.array(fun(sol.x))))<1e-6
c,d=sol.x; C,inv,ec,ej,es,Q,qb,j,r,fb=params(c,d); L=inv[2,2]/(2*np.pi*fb)**2
assert min(np.linalg.eigvalsh(C))>0 and min(C.sum(axis=1))>0
# Align local single-excitation phases so charge transition has real positive matrix element.
# Bus charge quadrature real in the chosen Fock phases.
if Q[0,1]<0: Q[:,1]*=-1;Q[1,:]*=-1
# RWA coupling positive in chosen gauge. Target |S> -> -exp(i2pi r T)|M> in rotating frame.
# In lab frame multiply exp(-i2pi f0*T), exactly 300 periods here.
phase=-np.exp(-2j*np.pi*(r-f0)*T) # multiplies received |1> to correct phase
# Non-RWA projected static model, using exact charge diagonalization, not fabrication extraction.
def kron3(a,b,c):return np.kron(np.kron(a,b),c)
def benchmark(nlev,N=24):
 _,_,ec_,ej_,es_,Q_,qb_,j_,r_,fb_=params(c,d,N)
 if Q_[0,1]<0: Q_[:,1]*=-1;Q_[1,:]*=-1
 I=np.eye(nlev); qs=Q_[:nlev,:nlev]; a=np.diag(np.sqrt(np.arange(1,nlev)),1); qbus=qb_*(a+a.T)
 H=kron3(np.diag(es_[:nlev]),I,I)+kron3(I,np.diag(es_[:nlev]),I)+kron3(I,I,np.diag(np.arange(nlev)*fb_))
 H+=inv[0,1]*kron3(qs,qs,I)/h+inv[0,2]*kron3(qs,I,qbus)/h+inv[1,2]*kron3(I,qs,qbus)/h
 vals,V=eigh(H/1e9); ix=nlev*nlev; X=V@((np.exp(-2j*np.pi*vals*1e9*T))[:,None]*V[[0,ix],:].T)
 X=X.reshape(nlev,nlev,nlev,2)
 # entanglement fidelity with target Bell: 1/4 sum over discarded S,B of |a0+a1|².
 amp=X[:,0,:,0]+phase*X[:,1,:,1]; Fe=float(np.sum(abs(amp)**2)/4)
 leak=float((np.sum(abs(X[:,2:,:,0])**2)+np.sum(abs(X[:,2:,:,1])**2))/2)
 vacsurv=float(abs(X[0,0,0,0])**2); swap=float(abs(X[0,1,0,1])**2)
 return dict(local_levels=nlev,charge_cutoff=N,dimension=nlev**3,entanglement_fidelity=Fe,memory_leakage=leak,vacuum_survival=vacsurv,transfer_population=swap)
rows=[benchmark(l,N) for N in (16,24) for l in (3,4,5,6)]
# RWA exact model on span {vac,S,M,B}; compare to analytical recurrence across 1001 times.
H=np.array([[0,0,0,0],[0,0,r,j],[0,r,0,j],[0,j,j,fb-f0]])
v,V=eigh(H); time=np.linspace(0,T,1001); amps=(V@((V[1,:])[:,None]*np.exp(-2j*np.pi*v[:,None]*time))).T
rwaF=float(abs(1+phase*amps[-1,2])**2/4); assert rwaF>1-1e-12
busmax=float(np.max(abs(amps[:,3])**2)); bus_formula=4*j*j/((fb-f0-r)**2+8*j*j); assert busmax<=bus_formula+1e-12
# prospective perturbation model: all frequency matrix element deviations bounded 10 kHz,
# operator norm <= max row sum 30 kHz. Duhamel probability error <=2pi T*30kHz.
# On N<=1, sum of independent decay/dephasing squared jump norms <=3/T1+3/(2Tphi).
# Exact scalar error bound using pi<22/7. This concerns RWA model only.
errorH=2*F(22,7)*F(60,10**9)*30000; errorD=F(60,10**9)*(3*20000+3*5000); robust=1-errorH-errorD
# Exact ideal identity uses recurrence integers, not floating circuit residual.
cert={'scope':'New static symmetric three-mode recurrence design; separate from R07 positive-control class. Exact unit fidelity in number-conserving model; finite-level non-RWA results are convergence diagnostics, not rigorous cutoff bounds or measured device performance.', 'm':m,'k':k,'gate_ns':60,'qubit_GHz':f0/1e9,'bus_GHz':fb/1e9,'coupling_cap_fF':c,'C_matrix_fF':(C*1e15).tolist(),'ground_caps_fF':(C.sum(axis=1)*1e15).tolist(),'bus_inductance_nH':L*1e9,'E_C_GHz':ec/1e9,'E_J_GHz':ej/1e9,'Ic_nA':2*e*h*ej/hbar*1e9,'anharmonicity_MHz':(es[2]-2*es[1])/1e6,'J_MHz':j/1e6,'direct_r_MHz':r/1e6,'detuning_MHz':(fb-f0)/1e6,'recurrence_residual_MHz':fun(sol.x),'RWA_fidelity_numeric':rwaF,'RWA_bus_occupation_max_analytic':bus_formula,'RWA_bus_occupation_sampled':busmax,'robust_RWA_lower_exact':str(robust),'robust_RWA_lower':float(robust),'robust_assumptions':'each of six independent real matrix entries within 10 kHz of target (vacuum fixed); local T1>=50us, Tphi>=100us on three modes, no leakage or drift outside this model','nonRWA':rows}
(DATA/'r09_bus_certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
with (DATA/'r09_bus_dynamics.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['time_ns','P_system','P_memory','P_bus']);w.writerows(zip(time*1e9,*[abs(amps[:,i])**2 for i in (1,2,3)]))
with (DATA/'r09_bus_nonrwa.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Lumped netlist for harmonic linearization only, with separate ground and mutual caps.
# L of transmons = phi0bar²/EJ; harmonic frequency differs from f01.
Ls=(hbar/(2*e))**2/(h*ej)
(DESIGN/'r09_bus_linear.cir').write_text(f'* R09 symmetric bus: proposed lumped small-signal circuit, no drive/readout extraction\nCs S 0 {C.sum(axis=1)[0]:.12g}\nCm M 0 {C.sum(axis=1)[1]:.12g}\nCb B 0 {C.sum(axis=1)[2]:.12g}\nCsb S B {c*1e-15:.12g}\nCmb M B {c*1e-15:.12g}\nLs S 0 {Ls:.12g}\nLm M 0 {Ls:.12g}\nLb B 0 {L:.12g}\n.end\n')
print(json.dumps(cert,indent=2))
