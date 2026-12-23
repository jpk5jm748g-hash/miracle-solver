#!/usr/bin/env python3
"""V4 exact Gaussian OU covariance and finite Fock Lindblad dephasing checks.
Requires numpy, scipy, matplotlib. Self-contained deterministic seed.
"""
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.linalg import solve_continuous_lyapunov, expm
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
FIG=BASE/'figures'; FIG.mkdir(exist_ok=True)
RES=BASE/'results'; RES.mkdir(exist_ok=True)

# Use exactly the V3 certified stable spinor+reservoir sample.
D=0.5; g=1.; gR=0.45; R=gamma=gammaR=1.
P=2.4; L=16.; kappaf=0.1; eta_perp=0.4
rho0=1.4; n0=1.; Gamma=2.4; qstar=15*np.pi/16
# j=0 only along Goldstone. Nonzero modes driven by stationary Gaussian field.
noise_eps=0.02; gaussian_a=0.06; phase_q0=0.3
Q=np.array([[1.0,0.0,-0.25],[0.0,0.35,0.0],[-0.25,0.0,0.8]])
assert eigvalsh(Q).min()>0
JMAX=160
C={}; M={}; Qj={}; specres=0.; mincov=1e9
for j in range(1,JMAX+1):
    k=2*np.pi*j/L; delta=kappaf*k*k; c=2*D*qstar*k
    mat=np.array([[-delta-1j*c,2*D*rho0*k*k,R*rho0],
                  [-(g+D*k*k/(2*rho0)),-delta-1j*c,-gR],
                  [-gamma,0.,-Gamma]], dtype=complex)
    qq=np.exp(-gaussian_a*k*k)*Q
    cov=solve_continuous_lyapunov(mat,-2*noise_eps*qq)
    resid=mat@cov+cov@mat.conj().T+2*noise_eps*qq
    relative=norm(resid)/(max(norm(2*noise_eps*qq),1.e-200))
    specres=max(specres,relative)
    mincov=min(mincov,eigvalsh(cov).min())
    C[j]=cov;M[j]=mat;Qj[j]=qq
assert specres<1.e-7 and mincov>-1.e-12

# All modes j in ± require the factor 2 for positive j.
def g1_spatial(x):
    acc=sum((2/L)*C[j][1,1].real*(1-np.cos(2*np.pi*j*x/L)) for j in C)
    return np.exp(-acc)
def g1_temporal(x,t):
    val=noise_eps*phase_q0*abs(t)/L
    for j in C:
        k=2*np.pi*j/L
        cross=(expm(M[j]*abs(t))@C[j])[1,1]
        val+=(2/L)*(C[j][1,1].real-np.real(np.exp(1j*k*x)*cross))
    return np.exp(-val)
# Check exact spectral-noise recovery S(w)=(iw-M)^-1 (2 eps Q) (-iw-M*)^-1.
noise_ident_err=0.; psdmin=1e9
for j in (1,3,8,14):
    mat=M[j]; qq=Qj[j]
    for w in (-6.5,-1.0,0.,0.7,6.5):
        inv=np.linalg.inv(1j*w*np.eye(3)-mat)
        spectrum=inv@(2*noise_eps*qq)@inv.conj().T
        back=(1j*w*np.eye(3)-mat)@spectrum@(-1j*w*np.eye(3)-mat.conj().T)/(2*noise_eps)
        noise_ident_err=max(noise_ident_err, norm(back-qq)/(norm(qq)+1.e-300))
        psdmin=min(psdmin, eigvalsh(spectrum).min())
assert noise_ident_err<1.e-8 and psdmin>-1.e-12

# Exact finite-dimensional Lindblad regression (not mean-field closure).
Nmax=8; n=9
ann=np.zeros((n,n),complex)
for m in range(1,n):ann[m-1,m]=np.sqrt(m)
cre=ann.conj().T; num=cre@ann
H=0.8*num+0.13*num@(num-np.eye(n))
I=np.eye(n)
def lindblad(J):
    JdagJ=J.conj().T@J
    return np.kron(J.conj(),J)-0.5*np.kron(I,JdagJ)-0.5*np.kron(JdagJ.T,I)
# column-major vectorization: vec(H rho)=(I⊗H)vec rho.
L0=-1j*(np.kron(I,H)-np.kron(H.T,I))+0.43*lindblad(cre)+lindblad(ann)
Ldeph=2*lindblad(num)
# Check exact charge-sector commutator identity.
communit=norm(L0@Ldeph-Ldeph@L0)
assert communit<1.e-10
z=0.43
p=z**np.arange(n);p/=p.sum(); ss=np.diag(p.astype(complex))
rhovec=ss.reshape(-1,order='F')
stationary=norm(L0@rhovec)
assert stationary<1.e-12
nbar=np.trace(num@ss).real
u=(ann@ss).reshape(-1,order='F')
v=(ann@ss@cre).reshape(-1,order='F')
G1=[];G2=[]
for tau in (0.,.5,1.7,4.3):
    e0=expm(tau*L0)
    a0=np.trace(cre@((e0@u).reshape((n,n),order='F')))/nbar
    b0=np.trace(num@((e0@v).reshape((n,n),order='F')))/(nbar*nbar)
    for eps in (0.,0.015,0.06,0.17):
        E=expm(tau*(L0+eps*Ldeph))
        a=np.trace(cre@((E@u).reshape((n,n),order='F')))/nbar
        b=np.trace(num@((E@v).reshape((n,n),order='F')))/(nbar*nbar)
        G1.append(abs(a-a0*np.exp(-eps*tau)))
        G2.append(abs(b-b0))
assert max(G1)<1.e-10 and max(G2)<1.e-10

plt.rcParams.update({'font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})
xx=np.linspace(0,L,201)
fig,ax=plt.subplots(figsize=(6.4,3.4))
ax.plot(xx,[g1_spatial(x) for x in xx],label=r'$|g^{(1)}(x,0)|$, full Gaussian Bogoliubov OU')
ax.plot(xx,np.ones_like(xx),':',label='pure collective dephasing (unchanged spatial)')
ax.set(xlabel='Ring separation $x$ (dimensionless)',ylabel='Normalized first-order coherence',title='V4 noise-resolved ring coherence')
ax.set_ylim(0.7,1.025);ax.legend(loc='lower center',frameon=False,fontsize=8)
fig.tight_layout();fig.savefig(FIG/'v4_gaussian_spatial.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(6.4,3.4))
times=np.linspace(0,32,65)
for x in (0.,L/4,L/2):ax.plot(times,[g1_temporal(x,t) for t in times],label=f'$x={x:g}$')
ax.set(xlabel='Time delay $\tau$ (dimensionless)',ylabel=r'$|g^{(1)}(x,\tau)|$',title='V4 exact spatiotemporal covariance response')
ax.set_ylim(0,1.03);ax.legend(frameon=False)
fig.tight_layout();fig.savefig(FIG/'v4_gaussian_temporal.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(6.4,3.4))
xx=np.linspace(0,30,200)
for eps in (0.01,0.05,0.15):
    ax.plot(xx,np.exp(-eps*xx),label=rf'$\epsilon={eps:g}$')
ax.set(xlabel='Delay $\tau$',ylabel='Dephasing factor in $g^{(1)}$',title='Exact quantum and nonlinear gauge-noise factor')
ax.set_ylim(0,1.02);ax.legend(frameon=False)
fig.tight_layout();fig.savefig(FIG/'v4_lindblad_dephasing.pdf');plt.close(fig)

metrics={'date_KST':'2026-11-23','previous_model':'V3 full continuum stable sample',
 'parameter_input':{'eps':noise_eps,'gaussian_smoothing_a':gaussian_a,'phase_noise_q0':phase_q0,'Q':Q.tolist(), 'jmax':JMAX},
 'Q_min_eigenvalue':float(eigvalsh(Q).min()),
 'lyapunov_max_relative_residual':float(specres),
 'covariance_min_eigenvalue':float(mincov),
 'cross_spectrum_noise_recovery_max_relative_error':float(noise_ident_err),
 'cross_spectrum_min_eigenvalue':float(psdmin),
 'finite_fock_cutoff':Nmax,'stationary_residual':float(stationary),
 'generator_commutator_norm':float(communit),
 'Lindblad_g1_exact_factor_max_abs_diff':float(max(G1)),
 'Lindblad_g2_invariance_max_abs_diff':float(max(G2)),
 'g1_spatial':{str(x):float(g1_spatial(x)) for x in (0,1,2,4,8,16)},
 'g1_temporal':{f'x={x};tau={tau}':float(g1_temporal(x,tau)) for x,tau in ((0,0),(0,5),(0,20),(4,2),(8,3))},
 'mean_density':float(nbar),'g2_zero':float(np.trace(num@ann@ss@cre).real/(nbar*nbar))}
(RES/'v4_noise_and_dephasing.json').write_text(json.dumps(metrics,indent=2),encoding='utf-8')
print(json.dumps(metrics,indent=2))
