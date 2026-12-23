"""Independent finite-density Bethe backflow benchmark; no external solver.
Analytic bounds in manuscript, ordinary float numerical checks here.
"""
import csv,json,sys,platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import solve
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'; FIG=ROOT/'figures'
c=1.; M=2/c; D=4/c**2
th=lambda x:2*np.arctan(x/c)
K=lambda x:2*c/(c*c+x*x)
Kp=lambda x:-4*c*x/(c*c+x*x)**2

def roots(I,L):
    x=2*np.pi*I/L
    for j in range(60):
        diff=x[:,None]-x[None,:]
        f=L*x+th(diff).sum(axis=1)-2*np.pi*I
        if np.max(np.abs(f)) < 1e-10: break
        a=K(diff); H=np.diag(L+a.sum(axis=1))-a
        x-=solve(H,f,assume_a='pos')
    r=float(np.max(np.abs(L*x+th(x[:,None]-x[None,:]).sum(axis=1)-2*np.pi*I)))
    assert r<1e-9
    return x,r

def sample(N,m):
    L=float(N); I=2*np.arange(N)-(N-1); x,r0=roots(I,L)
    holes=np.array([N//4,N//2,3*N//4][:m]); added=np.array([N+1+2*(N//6),-N-1-2*(N//7),N+3+2*(N//3)][:m])
    mask=np.ones(N,dtype=bool); mask[holes]=False
    I1=I.copy(); I1[holes]=added
    y,r1=roots(I1,L)
    h=x[holes]; p=y[holes]
    p0=np.array([brentq(lambda z:z+th(z-x).sum()/L-2*np.pi*j/L,-30,30,xtol=1e-13) for j in added])
    a=K(x[:,None]-x[None,:])/L; A=np.eye(N)+np.diag(a.sum(axis=1))-a
    s=(th(x[:,None]-h)-th(x[:,None]-p0)).sum(axis=1)
    u=solve(A,s,assume_a='pos')
    delta=L*(y[mask]-x[mask]); B=2*np.pi*m; n=N/L
    C=2*D*n*B**2+m*M*B*(4+M*n)
    R=float(np.max(np.abs(delta-u[mask])))
    E=float(np.sum(y*y-x*x)); Ehat=float(np.sum(p0*p0-h*h)+np.dot(2*x,u)/L)
    P=float(np.sum(y-x)); Phat=float(np.sum(p0-h)+np.sum(u)/L)
    exactP=2*np.pi*np.sum(added-I[holes])/L
    H1=2*max(np.max(np.abs(x)),np.max(np.abs(y)),np.max(np.abs(p0)))
    Eq=(m*H1*B*(2+M*n)+n*H1*C+n*B**2)/L
    assert np.max(np.abs(delta))<=B+1e-8
    assert np.max(np.abs(p-p0))<=B*(1+M*n)/L+1e-8
    assert R<=C/L+1e-8 and abs(E-Ehat)<=Eq+1e-8
    assert abs(P-exactP)<1e-8 and abs(Phat-exactP)<1e-8
    # v'(x) directly from differentiated dressing, including off-grid checks
    v=solve(A,2*x,assume_a='pos')
    grid=np.linspace(-20,20,1501); kg=K(grid[:,None]-x)/L
    vg=(2*grid+kg@v)/(1+kg.sum(axis=1))
    vp=(2+np.sum(Kp(grid[:,None]-x)*(v[None,:]-vg[:,None])/L,axis=1))/(1+kg.sum(axis=1))
    vlow=2/(1+M*n)
    assert vp.min()>=vlow-1e-10
    # Connected (mixed) two-excitation shift cancels at leading order.
    mixed=None
    if m>=2:
        yA,_=roots(np.where(np.arange(N)==holes[0],added[0],I),L)
        yB,_=roots(np.where(np.arange(N)==holes[1],added[1],I),L)
        IAB=I.copy(); IAB[holes[:2]]=added[:2]; yAB,_=roots(IAB,L)
        maskAB=np.ones(N,dtype=bool); maskAB[holes[:2]]=False
        mixed=float(np.max(np.abs(L*(yAB-yA-yB+x)[maskAB])))
        Cfun=lambda a:2*D*n*(2*np.pi*a)**2+a*M*(2*np.pi*a)*(4+M*n)
        assert mixed<=(Cfun(2)+2*Cfun(1))/L+1e-8
    return dict(N=N,m=m,root_residual=max(r0,r1),scaled_backflow_error=R,analytic_backflow_bound=C/L,energy_error=abs(E-Ehat),energy_bound=Eq,exact_momentum_error=abs(P-exactP),dressed_momentum_error=abs(Phat-exactP),min_velocity_derivative=float(vp.min()),velocity_lower_bound=vlow,mixed_shift=mixed)

rows=[sample(N,m) for m in (1,3) for N in (17,33,65,129,257,513)]
with (RES/'r04_backflow.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
fig,ax=plt.subplots(figsize=(6.4,3.8))
for m in (1,3):
    rr=[r for r in rows if r['m']==m]; ax.loglog([r['N'] for r in rr],[r['scaled_backflow_error'] for r in rr],'o-',label=f'{m} particle-hole pair(s)')
rr=[r for r in rows if r['m']==1]; ax.loglog([r['N'] for r in rr],[rr[0]['scaled_backflow_error']*rr[0]['N']/r['N'] for r in rr],'--',label='1/N reference')
ax.set(xlabel='Particle number N = L (benchmark units)',ylabel='Max scaled backflow error');ax.legend();fig.tight_layout();fig.savefig(FIG/'r04_backflow.pdf');plt.close(fig)
# Spectral Poisson broadening: positive atom versus smooth model; not a quantum force calculation.
eta=np.array([.2,.1,.05,.025,.0125,.00625]); atom=.01
# Cauchy density 1/(pi(1+w^2)), exact convolution at zero.
smooth=1/(1+eta); combined=smooth+atom/eta
with (RES/'r04_spectral_window.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['eta','smooth','with_atom']);w.writerows(zip(eta,smooth,combined))
# Exact lognormal moment perturbation formula: complex phase = 2*pi*integer.
# Numerical quadrature of the zeroth through sixth signed moments, normalized.
z,w=leggauss(400); z=12*z; w=12*w
moment_errors=[]
for j in range(7):
    integrand=np.exp(-.5*(z-j)**2)/np.sqrt(2*np.pi)*np.sin(2*np.pi*z)
    moment_errors.append(abs(float(w@integrand)))
assert max(moment_errors)<1e-8
summary={'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__,'c':c,'density':1,'rows':rows,'normalized_lognormal_signed_moment_quadrature_errors':moment_errors,'status':'PASS','scope':'local float benchmark, not interval arithmetic or quantum kinetic limit'}
(RES/'verification_r04.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
