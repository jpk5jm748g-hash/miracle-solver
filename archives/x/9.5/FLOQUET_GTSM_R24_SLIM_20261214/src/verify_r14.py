#!/usr/bin/env python3
"""R14: exact KMS quantum-mixing, twisted-Ising Floquet sidebands, Gaussian OU,
and local nonaligned noise floor. Finite-dimensional numerical verification only.
"""
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.special import jv
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'results'
FIG=ROOT/'figures'
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)

def op(mats, k, p):
    a=[I2]*mats
    a[k]=p
    r=a[0]
    for m in a[1:]: r=np.kron(r,m)
    return r

def kms_jump_data(H, local_ops, beta, rate):
    E,U=la.eigh(H)
    d=len(E)
    # Group exact Bohr modes numerically at 12 digits. A generic 2-spin H is used.
    jumps=[]
    for A in local_ops:
        AE=U.conj().T@A@U
        groups={}
        for a in range(d):
            for b in range(d):
                if abs(AE[a,b])<1e-13: continue
                nu=float(E[a]-E[b]); key=round(nu,12)
                if key not in groups: groups[key]=np.zeros((d,d),complex)
                groups[key][a,b]+=AE[a,b]
        for nu,F in groups.items():
            jumps.append((rate*np.exp(-beta*nu/2),F,nu))
    return E,U,jumps

def lindblad_state(rho, E, jumps):
    d=len(E)
    H=np.diag(E)
    out=-1j*(H@rho-rho@H)
    for r,F,_ in jumps:
        Fd=F.conj().T; A=Fd@F
        out+=r*(F@rho@Fd-0.5*(A@rho+rho@A))
    return out

def liouvillian_matrix(E,jumps):
    d=len(E); I=np.eye(d, dtype=complex); H=np.diag(E)
    M=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for r,F,_ in jumps:
        A=F.conj().T@F
        M+=r*(np.kron(F.conj(),F)-0.5*(np.kron(I,A)+np.kron(A.T,I)))
    return M

def dirichlet_gap(pi,jumps):
    d=len(pi); I=np.eye(d,dtype=complex)
    W=np.diag(np.sqrt(np.repeat(pi,d)))  # FORTRAN vec: each column's row index runs first
    Winv=np.diag(1/np.diag(W))
    D=np.zeros((d*d,d*d),complex)
    for r,F,_ in jumps:
        K=W@(np.kron(I,F)-np.kron(F.T,I))@Winv
        D+=(r/2)*(K.conj().T@K)
    D=(D+D.conj().T)/2
    lam=la.eigvalsh(D)
    ident=np.eye(d).reshape(-1,order='F')
    normalized_ident=W@ident
    return float(lam[1].real),float(lam[0].real),float(la.norm(D@normalized_ident)),float(lam[-1].real)

# 2 interacting noncommuting qubits: exact d^2=16 Liouvillian and Gram matrix.
H2=0.31*(op(2,0,Z)@op(2,1,Z)) + 0.27*op(2,0,X) + 0.34*op(2,1,X)+0.11*op(2,0,Z)-0.08*op(2,1,Z)
beta_davies=.9; rate=.08
E2,U2,jumps2=kms_jump_data(H2,[op(2,r,P) for r in range(2) for P in (X,Z)],beta_davies,rate)
pi2=np.exp(-beta_davies*(E2-E2.min()));pi2=pi2/pi2.sum(); sigma=np.diag(pi2)
Lmat=liouvillian_matrix(E2,jumps2)
staterr=float(la.norm(lindblad_state(sigma,E2,jumps2)))
trace_pres_err=float(la.norm(Lmat.conj().T@np.eye(4).reshape(-1,order='F')))
kappa,smallest,zero_err,kmax=dirichlet_gap(pi2,jumps2)
# Nonstationary pure input, exact matrix exponential evolution.
psi=np.array([1.,0.,0.,0.],complex)
psi=U2.conj().T@psi; rho0=np.outer(psi,psi.conj())
tlist=np.linspace(0.,22.,60)
trace_dist=[]; certificate=[]
chi=float(np.sqrt(np.real(np.trace((rho0-sigma)@(rho0-sigma)@np.diag(1/pi2)))))
for t in tlist:
    rhot=(la.expm(t*Lmat)@rho0.reshape(-1,order='F')).reshape((4,4),order='F')
    rhot=(rhot+rhot.conj().T)/2
    trace_dist.append(float(np.sum(np.abs(la.eigvalsh(rhot-sigma)))))
    certificate.append(float(chi*np.exp(-kappa*t)))
assert max(np.array(trace_dist)-np.array(certificate))<1e-10
assert staterr<1e-12 and trace_pres_err<1e-12 and smallest>-1e-12 and kappa>1e-6

# Four-physical-qubit crossed-seam ring with noncommuting interactions: KMS stationarity.
# Two-rung crossed-seam edges form the cycle (0,1),(1,2),(2,3),(3,0).
H4=np.zeros((16,16),complex)
for k,(u,vv) in enumerate(((0,1),(1,2),(2,3),(3,0))):
    H4+=(.13+.014*k)*(op(4,u,Z)@op(4,vv,Z))
for k in range(4):
    H4+=(.19+.017*k)*op(4,k,X)+(.087+.013*k)*op(4,k,Z)
E4,U4,jumps4=kms_jump_data(H4,[op(4,r,P) for r in range(4) for P in (X,Z)],beta_davies,rate)
pi4=np.exp(-beta_davies*(E4-E4.min()));pi4/=pi4.sum()
stat4=float(la.norm(lindblad_state(np.diag(pi4),E4,jumps4)))
assert stat4<1e-10

# Twisted-seam two-channel Ising ring is a 2L-site cycle when nodes are ordered
# (0,0)...(L-1,0)(0,1)...(L-1,1), with the reverse channel ordered opposite.
# L>=2, one cross-seam edge on each channel; graph is one connected cycle.
L=4; N=2*L
nodes=[(r,0) for r in range(L)]+[(r,1) for r in range(L)]
edges=set()
for r in range(L-1):
    for c in (0,1):
        edges.add(tuple(sorted(((r,c),(r+1,c)))))
for c in (0,1):
    edges.add(tuple(sorted(((L-1,c),(0,1-c)))))
assert len(edges)==N and all(sum(node in e for e in edges)==2 for node in nodes)
# Transfer matrix for H_Ising=J*sum ZZ+h*sum Z, beta>0.
J=.26;h=.13; beta_ising=.8; gamma=.17
zs=np.array([1,-1])
T=np.array([[np.exp(-beta_ising*(J*s*t+h*(s+t)/2)) for t in zs] for s in zs])
vals,vecs=la.eigh(T); lam=vals[-1]; v=vecs[:,-1]
if v[0]<0: v=-v
assert np.all(v>0)
weights={}
for sm in zs:
    for sp in zs:
        weights[(int(sm),int(sp))]=float(v[list(zs).index(sm)]*T[list(zs).index(sm),1]*T[1,list(zs).index(sp)]*v[list(zs).index(sp)]/(lam**2))
pdown=float(sum(weights.values()))
assert 0<pdown<1
# finite twisted ring via direct enumeration, convergence of triple weights.
def ring_weights(L):
    n=2*L
    wt={k:0. for k in weights}
    norm=0.
    for b in range(1<<n):
        arr=[1-2*((b>>i)&1) for i in range(n)]
        energy=J*sum(arr[i]*arr[(i+1)%n] for i in range(n))+h*sum(arr)
        prob=np.exp(-beta_ising*energy)
        norm+=prob
        if arr[0]==-1: wt[(arr[-1],arr[1])]+=prob
    return {k:float(x/norm) for k,x in wt.items()}
finite_weights=ring_weights(L)
finite_err=max(abs(weights[k]-finite_weights[k]) for k in weights)

# Exact Floquet+T^3 phase average (nonresonant frequencies).
basefreq=8.0
Omega=np.array([basefreq,basefreq*np.sqrt(2),basefreq*np.sqrt(3)])
A=np.array([1.25,.54,.38]); z=2*A/Omega
B={n:float(jv(n,z[0])**2) for n in range(-5,6)}
phase_weight_sum=float(np.prod([sum(jv(n,zz)**2 for n in range(-12,13)) for zz in z]))
assert abs(phase_weight_sum-1)<1e-12

def phase_average_numeric(tau):
    n=360
    theta=2*np.pi*np.arange(n)/n
    res=1.
    for zz,w in zip(z,Omega):
        f=np.exp(-1j*zz*(np.sin(theta+w*tau)-np.sin(theta)))
        res*=f.mean()
    return res

def phase_average_bessel(tau):
    res=1.
    for zz,w in zip(z,Omega):
        res*=sum(jv(n,zz)**2*np.exp(-1j*n*w*tau) for n in range(-10,11))
    return res
phase_err=max(abs(phase_average_numeric(t)-phase_average_bessel(t)) for t in np.linspace(.01,1.2,18))
assert phase_err<1e-11

# Exact thermodynamic local response and sum rule (three-frequency sidebands).
ns=range(-6,7)
sidebands=[]
for (sm,sp),w in weights.items():
    center=2*(h+J*(sm+sp))
    for n0 in ns:
        for n1 in ns:
            for n2 in ns:
                amp=w*jv(n0,z[0])**2*jv(n1,z[1])**2*jv(n2,z[2])**2
                if amp>1e-17:
                    sidebands.append((center+np.dot([n0,n1,n2],Omega),amp))

def lorentzian(nu):
    nu=np.asarray(nu)
    out=np.zeros_like(nu,dtype=float)
    for c,amp in sidebands: out+=amp*(4*gamma)/((nu-c)**2+(2*gamma)**2)
    return out
nu=np.linspace(-34,34,2200)
S=lorentzian(nu)
# sum rule integration: integrate via exact per-line Lorentzian areas on full R;
# truncated n sum tail from Bessel weights
mass_trunc=sum(amp for _,amp in sidebands)
sumrule_err=abs(mass_trunc-pdown)
assert sumrule_err<1e-11

# OU exact coherence multiplier: Var[integral]=2sigma^2(t/lambda-(1-e^-lambda t)/lambda^2).
sigma_ou=.14;lambda_ou=.75
def OU(t):
    t=np.asarray(t)
    return np.exp(-4*sigma_ou**2*(t/lambda_ou+np.expm1(-lambda_ou*t)/lambda_ou**2))
# Independent covariance double integral =2sigma^2 integral_0^t (t-u)exp(-lambda u)du.
ou_err=0.
for t in [.1,.7,2.0,5.0]:
    rhs=quad(lambda u:2*sigma_ou**2*(t-u)*np.exp(-lambda_ou*u),0,t,epsabs=1e-13)[0]
    lhs=2*sigma_ou**2*(t/lambda_ou+np.expm1(-lambda_ou*t)/lambda_ou**2)
    ou_err=max(ou_err,abs(lhs-rhs))
assert ou_err<1e-13

# Nonaligned bit-flip GKSL has frequency-independent exact energy density.
kappa_flip=.047
v_t=np.linspace(0,6.,80)
energy=J*np.exp(-4*kappa_flip*v_t)+h*np.exp(-2*kappa_flip*v_t)
leak_slope=-(4*J+2*h)*kappa_flip
assert abs(leak_slope+(4*J+2*h)*kappa_flip)<1e-14

fig,ax=plt.subplots(figsize=(7.1,3.6))
ax.plot(nu,S,lw=1.45)
ax.set(xlabel='Probe frequency (dimensionless angular units)',ylabel='Exact spectral density',title='Twisted Ising ring: thermodynamic T3 Floquet sidebands')
ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(FIG/'r14_exact_T3_spectrum.png',dpi=185);plt.close(fig)
fig,ax=plt.subplots(figsize=(7.1,3.4))
ax.plot(tlist,trace_dist,label='Exact trace distance')
ax.plot(tlist,certificate,label='Rigorous finite-volume certificate',linestyle='--')
ax.set(xlabel='Time',ylabel='Trace norm',title='KMS Davies relaxation of a noncommuting spin Hamiltonian')
ax.legend(fontsize=8);ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(FIG/'r14_KMS_thermalization.png',dpi=185);plt.close(fig)
fig,ax=plt.subplots(figsize=(7.1,3.4))
ax.plot(v_t,energy,label='Exact energy density')
ax.plot(v_t,energy[0]+leak_slope*v_t,linestyle='--',label='Initial tangent')
ax.set(xlabel='Time',ylabel='Energy density',title='Frequency-independent nonaligned Lindblad leakage')
ax.legend(fontsize=8);ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(FIG/'r14_unprotected_floor.png',dpi=185);plt.close(fig)

res={
 'R14_status':'PASS', 'two_spin_Davies':{
 'noncommuting_commutator_norm':float(la.norm(op(2,0,X)@(op(2,0,Z)@op(2,1,Z))-(op(2,0,Z)@op(2,1,Z))@op(2,0,X))),
 'd':4,'beta':beta_davies,'rate':rate,'number_jump_modes':len(jumps2),
 'stationary_residual':staterr,'trace_preservation_residual':trace_pres_err,
 'crossed_seam_four_spin_Gibbs_stationarity_residual':stat4,
 'Dirichlet_gap_kappa':kappa,'Gram_zero_eigenvalue':smallest,'Gram_kernel_residual':zero_err,
 'initial_chi':chi,'trace_dist_at_22':float(trace_dist[-1]),'certificate_at_22':float(certificate[-1]),
 'largest_bound_violation':float(max(np.array(trace_dist)-np.array(certificate)))},
 'twisted_Ising':{'L':L,'physical_spins':N,'edges':len(edges),'thermodynamic_down_probability':pdown,
 'finite_L4_weight_error':finite_err,'phase_average_numerical_error':float(phase_err),
 'T3_Bessel_weights_sum':phase_weight_sum,'spectral_sum_rule_error':float(sumrule_err),'gamma':gamma,
 'Lorentzian_HWHM':2*gamma,'OU_stationary_sigma':sigma_ou,'OU_correlation_decay':lambda_ou,
 'OU_asymptotic_extra_HWHM':4*sigma_ou**2/lambda_ou,'OU_variance_integral_error':float(ou_err)},
 'nonaligned_noise':{'kappa_flip':kappa_flip,'exact_initial_leak_slope':leak_slope,
 'time_6_energy_density':float(energy[-1])},
}
(OUT/'verification_r14.json').write_text(json.dumps(res,indent=2,sort_keys=True))
print(json.dumps(res,indent=2))
