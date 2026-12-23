"""R48 R47-annular-Green projected modal dynamics and 64-syndrome static-pulse benchmark.
Not a Maxwell-Pauli-Fierz computation. Physical electron radial and photon modes omitted;
retained: R47 m=1,3,... Coulomb Fourier modes plus R38 free angular spectrum.
The 12-pulse circuit is conditional two-proton-branch Coulomb with ideal local gates.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import jn_zeros,jv,iv,kv
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.constants import hbar,e,epsilon_0,pi,electron_mass
P=Path(__file__).resolve().parent
R,b,s,L,Z=20.,0.5,1.,30.,2.
a=1e-6
Ec=e*e/(4*pi*epsilon_0*a); omega_ref=hbar/(electron_mass*(R*a)**2)
K=Ec/hbar
xv,xw=leggauss(40);rv=(xv+1)/2;rw=xw/2
ph=2*pi*np.arange(72)/72
alpha=jn_zeros(1,1)[0]; norm=1/(pi*jv(2,alpha)**2)

def g(m,k,rad,source=s):
    kap=k*pi/(2*Z)
    U=iv(m,kap*source)*kv(m,kap*b)-kv(m,kap*source)*iv(m,kap*b)
    V=iv(m,kap*L)*kv(m,kap*rad)-kv(m,kap*L)*iv(m,kap*rad)
    D=iv(m,kap*L)*kv(m,kap*b)-kv(m,kap*L)*iv(m,kap*b)
    return U*V/D

# Circular g+ normalized disk probability. Retain full Z electron disk integration
# and source point at (a,0,0); packet robustness provided separately in R47.
coef={}
for mm in range(1,12,2):
    vals=[]
    for k in [1,3,5,7]:
      tot=0.
      for r,weight in zip(rv,rw):
        rho=R+r*np.cos(ph); z=r*np.sin(ph)
        ds=g(mm,k,rho)*np.cos(k*pi*z/(2*Z))
        tot += np.mean(ds)*weight*r*(2*pi)*norm*jv(1,alpha*r)**2
      vals.append(tot)
    coef[mm]=4/Z*sum(vals)
assert abs(coef[1]-3.37092090235e-8)<6e-13

def make_h(ncut):
    ms=np.arange(-ncut,ncut+1)
    H0=np.diag((((ms+.5)**2-.25)*omega_ref/2)).astype(complex)
    D=np.zeros((len(ms),len(ms)),complex)
    for i,m in enumerate(ms):
      for j,n in enumerate(ms):
        if abs(m-n)%2==1:D[i,j]=K*coef.get(abs(m-n),0)
    assert np.max(abs(D-D.conj().T))<1e-12
    return ms,H0,D

def diagnostics(ncut,T0):
    ms,H0,D=make_h(ncut)
    H=H0+D/2
    E,U=np.linalg.eigh(H)
    basis=(ms==0).astype(float)
    cs=U.conj().T@basis
    def probs(t):
      p=U@(np.exp(-1j*E*t)*cs)
      return np.abs(p)**2
    tgrid=np.linspace(0,.00020,1201)
    maxp=0; bestt=0
    for t in tgrid:
      p=probs(t)[ms==1][0]
      if p>maxp:maxp,bestt=float(p),float(t)
    v=probs(T0)
    return {'n_cut':ncut,'modes':list(map(int,ms)),'T_test_s':T0,
       'P_at_T_target':float(v[ms==1][0]),'P_at_T_wrong':float(v[ms==-1][0]),
       'P_at_T_outside_0_1':float(1-v[np.isin(ms,[0,1])].sum()),
       'P_total':float(v.sum()),'max_target_P_sampled_0_to_200us':maxp,
       'T_max_sampled_s':bestt,'max_target_probability_is_global_certificate':False}

X=np.array([[0,1],[1,0]],complex);Z2=np.diag([1,-1]);Had=(X+Z2)/np.sqrt(2)
HL=np.eye(3,dtype=complex);HL[1:,1:]=Had
Uideal=np.eye(6,dtype=complex);Uideal[4,4]=0;Uideal[5,5]=0;Uideal[4,5]=1;Uideal[5,4]=1
CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
idx=[2,3,4,5]; sgn=np.sign(coef[1]);
PL=np.diag([1,np.exp(1j*sgn*pi/4),np.exp(-1j*sgn*pi/4)])
PC=np.diag([np.exp(1j*sgn*pi/4),np.exp(-1j*sgn*pi/4)])

def build_gate(T):
    _,H0,D=make_h(1)
    Up=expm(-1j*(H0+D/2)*T)
    Um=expm(-1j*(H0-D/2)*T)
    Uraw=np.zeros((6,6),complex)
    Uraw[0::2,0::2]=Up
    Uraw[1::2,1::2]=Um
    gate=np.kron(np.eye(3),Had) @ np.kron(PL,PC) @ np.kron(HL,np.eye(2)) @ Uraw @ np.kron(HL,np.eye(2)) @ np.kron(np.eye(3),Had)
    LG=gate[np.ix_(idx,idx)]
    phase=np.angle(np.vdot(CNOT,LG))
    gate*=np.exp(-1j*phase)
    return gate,float(np.linalg.norm(gate[np.ix_(idx,idx)]-CNOT,ord=2)),float(np.linalg.norm(gate[np.ix_([0,1],idx)],ord=2))

# Optimize one scalar duration for the restricted physical Coulomb pulse model.
Ts=np.linspace(0.1e-6,200e-6,481)
err=np.array([build_gate(t)[1] for t in Ts])
winners=[]
for i in range(1,len(Ts)-1):
 if err[i]<=err[i-1] and err[i]<=err[i+1]:
  res=minimize_scalar(lambda t:build_gate(t)[1],bounds=(Ts[i-1],Ts[i+1]),method='bounded',options={'xatol':1e-12,'maxiter':100})
  winners.append((float(res.fun),float(res.x)))
winners.sort(); err_best,Tbest=(winners[0] if winners else (float(np.min(err)),float(Ts[np.argmin(err)])))
# Also run historic R43 duration and projected-area duration.
T_R43=4.341928729814932e-5
T_area=pi/(2*K*coef[1])
results=[diagnostics(c,T_R43) for c in [1,3,5]]

# Full six-outcome branch tree on 6 qutrits and one resettable ancilla.
shape=(3,)*6+(2,)
start=np.zeros(shape,complex)
for i in range(8):
 indices=[]
 for k in range(3):
  v=1+((i>>k)&1);indices.extend((v,v))
 start[tuple(indices)+(0,)]=2**(-1.5)

def gate_on(state,U,targ):
    perm=[targ,6]+[i for i in range(6) if i!=targ]
    y=np.transpose(state,perm).reshape(6,-1)
    y=U@y
    return np.transpose(y.reshape((3,2)+(3,)*5),np.argsort(perm))

def local(state,U,targ):
    return np.moveaxis(np.tensordot(U,state,axes=(1,targ)),0,targ)

def syndromes(U):
    states={0:start.copy()}
    for k in range(6):
      new={};isX=(k>=3);p=k%3;targets=(2*p,2*p+1)
      for prefix,psi in states.items():
        if isX:
          for a in targets:psi=local(psi,HL,a)
        for a in targets:psi=gate_on(psi,U,a)
        if isX:
          for a in targets:psi=local(psi,HL,a)
        for bit in (0,1):
          branch=np.zeros_like(psi)
          branch[...,0]=psi[...,bit] # ideal collapse and reset
          new[prefix|(bit<<k)]=branch
      states=new
    probs=np.zeros(64)
    for k,st in states.items():probs[k]=np.linalg.norm(st)**2
    assert abs(probs.sum()-1)<1e-10,probs.sum()
    return probs
Uopt,eg,leak=build_gate(Tbest)
Uold,eg_old,leak_old=build_gate(T_R43)
popt=syndromes(Uopt); pold=syndromes(Uold);pideal=syndromes(Uideal)
assert abs(pideal[0]-1)<1e-12
assert max(abs(pideal[1:]))<1e-12
out={'model':'R47 finite-cylinder Dirichlet static Green, electron circular transverse Bessel frozen, R38 angular free kinetics, classical fixed proton positions; no photons/phonons',
'quantum_fidelity_claim_for_full_device':False,'electronic_ang_frequency_ref_rad_s':omega_ref,
'coulomb_energy_J':Ec,'coulomb_harmonics_dimless':{str(k):float(v) for k,v in coef.items()},
'raw_conditional_branch_control_peak_rad_s':K*coef[1]/2,'R43_required_angular_peak_rad_s':4*omega_ref,
'conditional_full_space_operator_bound_rad_s':K*4.872446483487383e-7/2,
'R43_peak_gate_inherited_unchanged_is_forbidden_by_R46_norm_bound':bool(4*omega_ref*np.sqrt(2)>K*4.872446483487383e-7/2),
'duration_R43_seconds':T_R43,'duration_area_seconds':T_area,'opt_duration_s':Tbest,
'optimal_gate_projected_operator_norm_error':eg,'optimal_out_of_code_operator_norm':leak,
'R43_duration_projected_operator_norm_error':eg_old,
'R43_duration_out_of_code_operator_norm':leak_old,
'3D_electronic_radial_photonic_modes_fully_simulated':False,'angular_mode_convergence':results,
'syndrome_labels':'bit k=0,1,2 ZZ per three Bell pairs; k=3,4,5 XX',
'ideal_64_probabilities':pideal.tolist(),
'physical_static_optimized_model_64_probabilities':popt.tolist(),
'physical_static_R43_duration_model_64_probabilities':pold.tolist(),
'ideal_bell_input_allplus_R43_duration':float(pold[0]),
'ideal_bell_input_allplus_optimized_duration':float(popt[0]),
'classical_outcome_L1_vs_ideal_optimized_model':float(2*(1-popt[0])),
'classical_outcome_L1_vs_ideal_R43_duration_model':float(2*(1-pold[0])),
'quantum_instrument_complete_error_certified':False,
'calibration_note':'Gate conversion copied from R42; no actual ancilla initialization/measurement Hamiltonian or emitted photon field'}
(P/'quantum_projected.json').write_text(json.dumps(out,indent=2))
print('COULOMB_HARMONICS',coef, 'REFERENCE',omega_ref)
print('R43 T',T_R43,'static optimized',Tbest,'gate error',eg,'gate leakage',leak)
for x in results:print('N',x['n_cut'],'P_target',x['P_at_T_target'],'P_wrong',x['P_at_T_wrong'],'maxP_till_200us',x['max_target_P_sampled_0_to_200us'])
print('ALLPLUS',pold[0],popt[0], 'L1',2*(1-popt[0]))
