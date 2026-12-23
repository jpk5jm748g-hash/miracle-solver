#!/usr/bin/env python3
"""R04: exact block norm, finite-length certified edge-energy bounds,
correlated-Gaussian yield bounds, and finite BdG controls. Experimental
identification and continuum-derived device parameters are NOT claimed.
Run from any working directory: python r04_verify.py.
"""
from pathlib import Path
import json
from math import sqrt,log,exp,pi
import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from spinful_verify import spinful_chain, bloch

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
I=sp.I
sy=sp.Matrix([[0,-I],[I,0]])
I2=sp.eye(2);ZERO=sp.zeros(2)
t=sp.Integer(1);alpha=sp.Rational(3,5)
# site-major Nambu ordering (e up,e down,h up,h down)
eblock=-t*I2-I*alpha*sy
T=sp.diag(eblock,-eblock.conjugate())
assert sp.simplify(T.conjugate().T*T-sp.Rational(34,25)*sp.eye(4))==sp.zeros(4)
assert sp.simplify(T*T.conjugate().T-sp.Rational(34,25)*sp.eye(4))==sp.zeros(4)
# check onsite/normal bond Fourier reconstruction against the R03 4x4 BdG.
sx=np.array([[0,1],[1,0]],complex)
sy_np=np.array([[0,-1j],[1j,0]],complex)
onsite_h=+np.eye(2)-1j*0*np.eye(2)+1.8*sx   # -mu=+1
D=1j*.4*sy_np
H0=np.block([[onsite_h,D],[-D,-onsite_h]])
TN=np.array(T.tolist(),dtype=complex)
for k in (0.,.13,.8,2.,pi):
 h=H0+TN*np.exp(1j*k)+TN.conj().T*np.exp(-1j*k)
 assert np.max(abs(h-bloch(k)))<1e-12
b=sqrt(34)/5
g=19/100
# Full one-parameter resolvent weight: choose 0<eta<1.
# For eta=1/2 this reduces to the original CT constant;
# choosing eta close to one can sharply improve long-wire certificates.
def certificate(L,eta=.5):
  assert 0<eta<1
  rate=1+eta*g/(2*b)   # e^kappa; exact formula algebraic
  kk=log(rate)
  Ctheta=b/((1-eta)*g)
  tail=Ctheta*rate**(-(L+1))/sqrt(1-rate**(-2))
  if tail>=1:return dict(L=L,eta=eta,kappa=kk,tail_upper=tail,certified=False)
  splitting=b*Ctheta*rate**(-(L+1))/sqrt(1-tail*tail)
  return dict(L=L,eta=eta,kappa=kk,tail_upper=tail,energy_upper=splitting,certified=True)

choices={64:.5,96:.9,128:.9,192:.93,256:.95,384:.97,512:.975}
bounds=[certificate(L,eta) for L,eta in choices.items()]
old_bounds=[certificate(L,.5) for L in choices]
for row in bounds:
 if row['certified']: assert row['energy_upper']>0

# Verify the eta-dependent analytic envelope using exact algebraic
# form for the attenuation: exp(-kappa) = 1/(1+eta*g/(2*b)).
from mpmath import iv
iv.dps=60
def interval_upper(L,eta_n,eta_d):
  bb=iv.sqrt(iv.mpf(34))/5
  gg=iv.mpf(19)/100
  eta=iv.mpf(eta_n)/eta_d
  rate=1+eta*gg/(2*bb)
  cc=bb/((1-eta)*gg)
  tail=cc*rate**(-(L+1))/iv.sqrt(1-rate**(-2))
  val=bb*cc*rate**(-(L+1))/iv.sqrt(1-tail**2)
  return val
for L,(num,den) in {128:(9,10),192:(93,100),256:(19,20),384:(97,100),512:(39,40)}.items():
 assert certificate(L,num/den)['certified']
 interval=interval_upper(L,num,den)
 assert float(interval.a)<=certificate(L,num/den)['energy_upper']<=float(interval.b)*(1+1e-12)

def nearzero(H):
 vals=eigsh(csr_matrix(H),k=4,sigma=0,which='LM',return_eigenvectors=False,tol=1e-10,maxiter=10000)
 vals=np.sort(np.abs(vals))
 return float(vals[0]),float(vals[2])

lengths=[64,96,128,192,256]
finite=[]
for L in lengths:
 d=np.zeros(L)
 clean_first,clean_second=nearzero(spinful_chain(L))
 d[:4]=[7.,-4.,3.,-6.]
 pert_first,pert_second=nearzero(spinful_chain(L,dmu=d))
 cert=certificate(L,choices[L])
 if cert['certified']:
  assert clean_first<=cert['energy_upper']*(1+1e-6)+2e-11
 finite.append(dict(L=L,clean_first=clean_first,clean_second=clean_second,
                    strong_local_defect_first=pert_first,strong_local_defect_second=pert_second,
                    certified_upper=cert.get('energy_upper')))

# Gaussian correlated finite-device distribution: covariance_{ij}=sigma^2 rho^{|i-j|}.
# No independence is used in P(max|dmu|<=r)>=1-2L exp[-r^2/(2sigma^2)].
L=64;sigma=1/40;r=.1;rho=.5
lower=max(0.,1-2*L*exp(-r*r/(2*sigma*sigma)))
sharp_lower=1-2*L*norm.sf(r/sigma)
assert sharp_lower>lower
# Positive definiteness of Toeplitz AR(1) covariance; numerical sample is
# a simulation check, NOT the proof of the marginal tail theorem.
cov=np.fromfunction(lambda i,j:sigma*sigma*rho**np.abs(i-j),(L,L))
assert np.min(np.linalg.eigvalsh(cov))>0
rng=np.random.default_rng(20261116)
num=10000
samples=rng.multivariate_normal(np.zeros(L),cov,size=num)
observed=float(np.mean(np.max(np.abs(samples),axis=1)<r))
# Finite-volume empirical fraction is an estimator, not a proof of probability.
assert 0<observed<1 and lower>0

# Construct finite tight-binding scattering realisation equivalence under
# a unitary change of internal basis, valid at every non-resonant energy.
from scipy.linalg import eigh
H=spinful_chain(12)
w,v=eigh(H)
# deterministic local probe couplings for two Nambu contacts
W=np.zeros((H.shape[0],8),complex)
for lead,j in enumerate([0,11]):
 for sector in [0,1]:
  for spin in [0,1]:
   idx=sector*24+2*j+spin
   W[idx,4*lead+2*sector+spin]=sqrt(.055)
def S(x,coupling,energy):
 return np.eye(coupling.shape[1])-1j*coupling.conj().T@np.linalg.solve(
     energy*np.eye(x.shape[0])-x+0.5j*coupling@coupling.conj().T,coupling)
Hdot=np.diag(w);Wdot=v.conj().T@W
scat_error=max(float(np.max(abs(S(H,W,e)-S(Hdot,Wdot,e)))) for e in [-.3,-.12,0.,.08,.31])
assert scat_error<3e-11

fig,ax=plt.subplots(figsize=(7.0,3.45))
ax.semilogy([r['L'] for r in finite],[r['clean_first'] for r in finite],'o-',label='Finite spinful clean BdG')
ax.semilogy([r['L'] for r in finite],[r['strong_local_defect_first'] for r in finite],'s-',label='Strong boundary potential')
ax.semilogy([r['L'] for r in old_bounds if r['certified']],[r['energy_upper'] for r in old_bounds if r['certified']],
           ':',label='CT upper bound (eta=1/2)')
ax.semilogy([r['L'] for r in bounds if r['certified']],[r['energy_upper'] for r in bounds if r['certified']],
           '--',label='Sharper proved CT upper bound (rational eta)')
ax.set(xlabel='Length L (sites)',ylabel='Lowest |BdG energy| / t',
       title='Rigorous finite-length envelope versus numerical energies')
ax.set_xlim(55,530); ax.grid(alpha=.25);ax.legend(loc='upper right',fontsize=7.9)
fig.tight_layout();fig.savefig(FIG/'r04_edge_envelope.pdf');plt.close(fig)

# A separate visualization of the probability bound and 10,000 draws,
# explicitly indicates empirical point is not an exact certification.
fig,ax=plt.subplots(figsize=(6.9,2.8))
ax.bar(['Exponential\ntail bound','Sharp marginal\nGaussian bound','Observed\n10,000 draws'],[lower,sharp_lower,observed])
ax.set(ylim=(0,1.05),ylabel='Probability / relative frequency',
       title='Correlated manufacturing-error event (L=64, r=0.1t)')
for i,val in enumerate((lower,sharp_lower,observed)):ax.text(i,val+.015,f'{val:.6f}',ha='center',fontsize=10)
fig.tight_layout();fig.savefig(FIG/'r04_correlated_gaussian.pdf');plt.close(fig)

result=dict(status='PASS',t=1,alpha='3/5',gap_lower='19/100',
            block_hopping_squared_norm_exact='34/25',CT_parameter_rule='0<eta<1; kappa=log(1+eta*g/(2*b)); C=b/((1-eta)*g)',
            certified_bounds=bounds,original_eta_half_bounds=old_bounds,finite_open_chain=finite,
            gaussian_covariance='sigma^2*rho^abs(i-j)',gaussian_sigma=sigma,
            gaussian_rho=rho,gaussian_radius=r,gaussian_L=L,
            gaussian_union_lower=lower,gaussian_sharp_marginal_lower=sharp_lower,gaussian_empirical_frequency_10000=observed,
            finite_dot_scattering_basis_invariance_max_residual=scat_error,
            scoping='All numerical results concern specified BdG matrices; no fabricated hardware or unique Majorana inference.')
(ROOT/'r04_verification_results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:result[k] for k in ('status','block_hopping_squared_norm_exact','certified_bounds','finite_open_chain','gaussian_union_lower','gaussian_sharp_marginal_lower','finite_dot_scattering_basis_invariance_max_residual')},indent=2))
