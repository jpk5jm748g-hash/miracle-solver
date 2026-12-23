#!/usr/bin/env python3
"""Reproducible independent tests of V5 exact formulas; not experimental data.
Outputs verified JSON and three embedded vector figures.
"""
from pathlib import Path
import json
import math
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.special import jv, j0, jn_zeros
from scipy.integrate import quad
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG = ROOT/'figures'
RES = ROOT/'results'
FIG.mkdir(exist_ok=True)
RES.mkdir(exist_ok=True)

sig2, corrtime, eps = 0.4, 0.6, 0.4*0.6
omega = 1.5

def ell_ou(t):
    t = np.asarray(t, dtype=float)
    # expm1 stabilizes the small-t regime
    return sig2*(corrtime*t + corrtime**2*np.expm1(-t/corrtime))

def ell_harm(t):
    t = np.asarray(t, dtype=float)
    return sig2/omega**2*(1-np.cos(omega*t))

def ell_echo(t):
    t = np.asarray(t, dtype=float)
    h=t/2
    u=-np.expm1(-h/corrtime)
    return sig2*(corrtime*t - 2*corrtime**2*u - corrtime**2*u*u)

# Independent integral checks, including the oscillatory (sign-changing) covariance.
times = [0.03,0.12,0.4,0.8,1.3,2.2,3.0,5.0,8.1]
err_ou = max(abs(quad(lambda u:(t-u)*sig2*np.exp(-u/corrtime),0,t,epsabs=2e-14)[0]-ell_ou(t)) for t in times)
err_harm = max(abs(quad(lambda u:(t-u)*sig2*np.cos(omega*u),0,t,epsabs=2e-14)[0]-ell_harm(t)) for t in times)
assert err_ou<4e-13,(err_ou, "OU")
assert err_harm<4e-13,(err_harm, "harmonic")

# Analytical OU cross-interval covariance independently calculated by nested integration.
def ell_echo_quad(t):
    h=t/2
    var=2*quad(lambda u:(h-u)*sig2*np.exp(-u/corrtime),0,h,epsabs=2e-13)[0]
    cov=quad(lambda u:quad(lambda v:sig2*np.exp(-(v-u)/corrtime),h,2*h,epsabs=2e-13)[0],0,h,epsabs=2e-13)[0]
    return var-cov
err_echo=max(abs(ell_echo_quad(t)-ell_echo(t)) for t in [0.05,0.1,0.2,0.6,1.4,3.0,5.0])
assert err_echo<2e-13,err_echo
assert np.min(ell_echo(np.linspace(0.1,20,200)))>=-1e-13

# Stationary harmonic K(t)=sigma^2 cos(omega t) is positive semidefinite.
tgrid=np.linspace(-5,5,37)
Kh=sig2*np.cos(omega*(tgrid[:,None]-tgrid[None,:]))
min_eig=float(eigvalsh(Kh).min())
assert min_eig>-5e-13,min_eig
revival_abs_err=max(abs(np.exp(-ell_harm(2*np.pi*n/omega))-1) for n in range(1,7))
assert revival_abs_err<2e-15,revival_abs_err

# T^3 phases, exact separated phase integral and positive Bessel-weight expansion.
freq=np.sqrt([2.0,3.0,5.0])
z=np.array([1.0,1.3,1.7])
phis=2*np.pi*np.arange(2048)/2048
T=np.array([0.04,0.31,1.04,2.4,3.1,4.71])
max_phase_err=0.0
max_bessel_exp_err=0.0
M=15
norms=[]
for k in range(3):
    js=np.arange(-M,M+1)
    weights=jv(js,z[k])**2
    norms.append(float(weights.sum()))
    for t in T:
        theta=z[k]*(np.sin(freq[k]*t+phis)-np.sin(phis))
        numerical=np.mean(np.exp(-1j*theta))
        closed=j0(2*z[k]*np.sin(freq[k]*t/2))
        max_phase_err=max(max_phase_err,abs(numerical-closed))
        series=np.sum(weights*np.exp(1j*js*freq[k]*t))
        max_bessel_exp_err=max(max_bessel_exp_err,abs(series-closed))
assert max_phase_err<5e-14, max_phase_err
assert max_bessel_exp_err<5e-14,max_bessel_exp_err
assert max(abs(a-1) for a in norms)<4e-15,norms

# Independent 3D randomized phase quadrature at one time, 72^3 points.
t0=1.07
angles=2*np.pi*np.arange(72)/72
fx=[]
for k in range(3):
    fx.append(np.exp(-1j*z[k]*(np.sin(freq[k]*t0+angles)-np.sin(angles))))
full3=(fx[0][:,None,None]*fx[1][None,:,None]*fx[2][None,None,:]).mean()
closed3=np.prod([j0(2*z[k]*np.sin(freq[k]*t0/2)) for k in range(3)])
err3=abs(full3-closed3)
assert err3<2e-14,err3

# Exact zero of the central comb coefficient (no claim for overlapping broadened spectrum).
z0=float(jn_zeros(0,1)[0])
central=float(j0(z0)**2*j0(z[1])**2*j0(z[2])**2)
assert abs(central)<1e-30,central

# Inversion via exact triangular integration and certified measurement error.
K=lambda t: sig2*np.exp(-np.abs(t)/corrtime)
t_eval, delta = 1.6, 2e-5
hs=np.linspace(0.06,0.7,80)
actual=[]
bounds=[]
triangle_err=0.0
for h in hs:
    eq_fd=(ell_ou(t_eval+h)-2*ell_ou(t_eval)+ell_ou(t_eval-h))/h**2
    eq_tri=quad(lambda u:(h-abs(u))*K(t_eval+u)/(h*h),-h,h,points=[0],epsabs=3e-14)[0]
    triangle_err=max(triangle_err,abs(eq_fd-eq_tri))
    # adversarial bounded errors: +delta,-delta,+delta
    observable=eq_fd+4*delta/h**2
    err=abs(observable-K(t_eval))
    M2=(sig2/corrtime**2)*np.exp(-(t_eval-h)/corrtime)
    bound=M2*h*h/12+4*delta/h**2
    actual.append(err)
    bounds.append(bound)
    assert err<=bound+2e-12,(h,err,bound)
assert triangle_err<6e-12,triangle_err

# Time-sliced finite-Fock quantum Lindblad number-covariance check.
d=5
I=np.eye(d,dtype=complex)
N=np.diag(np.arange(d).astype(complex))
a=np.zeros((d,d),complex)
for n in range(1,d):
    a[n-1,n]=np.sqrt(n)
ad=a.conj().T
H=0.4*N+0.08*(N@(N-I))
def dissipator(J):
    JJ=J.conj().T@J
    return np.kron(J.conj(),J)-0.5*(np.kron(I,JJ)+np.kron(JJ.T,I))
def commutator(H):
    return np.kron(I,H)-np.kron(H.T,I)
B=-1j*commutator(N)
Hpart=-1j*commutator(H)
Lplus=dissipator(ad)
Lminus=dissipator(a)
def baseline(t):
    return Hpart+(0.15+0.05*np.sin(np.sqrt(2)*t))*Lplus+(0.30+0.06*np.cos(np.sqrt(3)*t))*Lminus

def run_mat(X,with_noise):
    v=np.asarray(X,complex).flatten(order='F')
    steps=24
    dt=2.4/steps
    for j in range(steps):
        t=(j+0.5)*dt
        xit=0.12*np.cos(0.7*t)+0.08*np.sin(1.1*t)
        Mat=baseline(t)+(xit*B if with_noise else 0)
        v=expm(dt*Mat)@v
    return v

def theta_integrated():
    # identical midpoint integration as run_mat
    dt=2.4/24
    return sum(dt*(0.12*np.cos(0.7*(j+0.5)*dt)+0.08*np.sin(1.1*(j+0.5)*dt)) for j in range(24))
theta=theta_integrated()
X1=np.zeros((d,d),complex);X1[1,0]=1.0 # [N,X1]=X1
X0=np.diag([0.1,0.2,0.25,0.25,0.2]).astype(complex)
qerr=norm(run_mat(X1,True)-np.exp(-1j*theta)*run_mat(X1,False))
zeroerr=norm(run_mat(X0,True)-run_mat(X0,False))
assert qerr<4e-14,qerr
assert zeroerr<4e-14,zeroerr

# As independent Gaussian integration, compare Gauss-Hermite expectation to analytic q-sector factor.
from numpy.polynomial.hermite import hermgauss
x,w=hermgauss(52)
var=2*ell_ou(1.25)
hermite=np.sum(w*np.exp(-1j*np.sqrt(2*var)*x))/np.sqrt(np.pi)
charerr=abs(hermite-np.exp(-ell_ou(1.25)))
assert charerr<2e-14,charerr

# Figure: OU crossover, harmonic revival and white-noise asymptote.
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42})
t=np.linspace(0,12,800)
fig,ax=plt.subplots(figsize=(6.6,3.2))
ax.plot(t,np.exp(-ell_ou(t)),label='OU colored noise',lw=1.8)
ax.plot(t,np.exp(-ell_harm(t)),label='Harmonic Gaussian noise',lw=1.35)
ax.plot(t,np.exp(-eps*t),'--',label='White-noise comparison',lw=1.2)
ax.set(xlabel='Delay |τ| (model time)',ylabel='Collective coherence factor',ylim=(0,1.05),xlim=(0,12))
ax.grid(alpha=0.2);ax.legend(loc='lower right',fontsize=8)
fig.tight_layout();fig.savefig(FIG/'v5_colored_noise.pdf',bbox_inches='tight');plt.close(fig)

# Figure: strongest positive 3D sidebands and exact central comb coefficient.
from itertools import product
entries=[]
for m in product(range(-3,4),repeat=3):
    weight=float(np.prod([jv(m[k],z[k])**2 for k in range(3)]))
    entries.append((weight,float(np.dot(m,freq)),m))
strong=sorted(entries,reverse=True)[:25]
strong=sorted(strong,key=lambda x:x[1])
xx=np.asarray([r[1] for r in strong]);yy=np.asarray([r[0] for r in strong]);
fig,axs=plt.subplots(2,1,figsize=(6.6,5.3),gridspec_kw={'height_ratios':[1.4,1]})
axs[0].vlines(xx,0,yy,lw=1.45)
axs[0].plot(xx,yy,'.',ms=3)
axs[0].set(ylabel='Normalized sideband weight',xlabel='Frequency offset m·Ω (model units)')
axs[0].grid(alpha=0.18)
xs=np.linspace(0,4.2,450)
car=(j0(xs)**2)*(j0(z[1])**2)*(j0(z[2])**2)
axs[1].plot(xs,car,lw=1.6)
axs[1].axvline(z0,ls='--',lw=1.1,label=f'First J₀ zero: {z0:.6f}')
axs[1].set(xlabel='First-tone modulation index z₁',ylabel='Central comb coefficient w₀₀₀',xlim=(0,4.2))
axs[1].grid(alpha=0.18);axs[1].legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'v5_t3_sidebands.pdf',bbox_inches='tight');plt.close(fig)

# Figure: inverse finite resolution bound and echo vs uncontrolled.
fig,axs=plt.subplots(2,1,figsize=(6.6,5.2))
axs[0].plot(hs,actual,label='Actual absolute error',lw=1.7)
axs[0].plot(hs,bounds,'--',label='Proved C² + noise bound',lw=1.4)
axs[0].set(xlabel='Finite-difference half-step h',ylabel='Error in K(1.6)')
axs[0].grid(alpha=0.18);axs[0].legend(fontsize=8)
zz=np.linspace(0,5,400)
axs[1].plot(zz,np.exp(-ell_ou(zz)),label='Uncontrolled phase',lw=1.6)
axs[1].plot(zz,np.exp(-ell_echo(zz)),label='Sign-toggled differential phase',lw=1.6)
axs[1].set(xlabel='Duration T (model time)',ylabel='Exact Gaussian coherence factor',ylim=(0,1.04))
axs[1].grid(alpha=0.18);axs[1].legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'v5_inverse_echo.pdf',bbox_inches='tight');plt.close(fig)

result={
    'status':'PASS',
    'scope':'synthetic dimensionless model and independent mathematical cross-checks; not experimental data',
    'OU_quadrature_max_abs_error':float(err_ou),
    'harmonic_quadrature_max_abs_error':float(err_harm),
    'OU_echo_quadrature_max_abs_error':float(err_echo),
    'harmonic_stationary_K_gram_min_eigenvalue':min_eig,
    'harmonic_exact_revival_max_abs_error':float(revival_abs_err),
    'T3_single_phase_integration_max_abs_error':float(max_phase_err),
    'T3_Fourier_Bessel_identity_max_abs_error':float(max_bessel_exp_err),
    'T3_three_dimensional_phase_quadrature_abs_error':float(err3),
    'T3_three_factor_weight_sums':norms,
    'Bessel_first_J0_zero':z0,
    'central_comb_weight_at_J0_zero':central,
    'inverse_second_difference_vs_triangular_quadrature_max_error':float(triangle_err),
    'inverse_estimator_bound_all_test_steps':True,
    'inverse_actual_error_max':float(max(actual)),
    'inverse_upper_bound_max':float(max(bounds)),
    'finite_Fock_levels':d,
    'Fock_colored_path_q1_factorization_abs_error':float(qerr),
    'Fock_colored_path_q0_invariance_abs_error':float(zeroerr),
    'OU_Gaussian_characteristic_hermite_error':float(charerr),
    'figures':[f.name for f in [FIG/'v5_colored_noise.pdf',FIG/'v5_t3_sidebands.pdf',FIG/'v5_inverse_echo.pdf']]
}
(RES/'v5_colored_t3_verification.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(result,indent=2))
