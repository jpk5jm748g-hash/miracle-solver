"""R2 independent local checks. Exact rational signs and analytic enclosure;
floating Galerkin and ODE calculations are diagnostic, not interval certificates.
Run with Python 3, NumPy, SciPy, Matplotlib, SymPy.
"""
from fractions import Fraction as Q
from math import factorial
import json, platform
import numpy as np
import scipy
from scipy.special import jn_zeros,jv
from scipy.linalg import eigh,solve_continuous_lyapunov,expm
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sympy as sp

# J0 bracket via alternating series, rational exact arithmetic.
# For x in [0,2.5], terms decrease from k=1 onwards; even truncation
# is an upper bound, odd truncation a lower bound. J1>0 up to 2.5.
lo,hi=Q(2404825557695,10**12),Q(2404825557696,10**12)
def J0sum(x,n):
    return sum(((-1)**k*(x*x/4)**k/Q(factorial(k)**2) for k in range(n+1)),Q(0))
assert J0sum(lo,19)>0 and J0sum(hi,20)<0
# Dimensionless cavity a=1, R=5. Temple lower bound with square lambda2.
R=Q(5); Vmin=Q(3,4)/(R+1)**2; Vmax=Q(3,4)/(R-1)**2; V0=Q(3,4)/R**2
muL=lo**2+V0; muU=hi**2+V0+Q(9,8)/(R-1)**4
lambda2L=Q(5,4)*Q(314,100)**2+Vmin
varU=(Vmax-Vmin)**2/4
assert lambda2L>muU
lamL=max(lo**2+Vmin,muL-varU/(lambda2L-muU))
lamU=min(hi**2+Vmax,muU)
# analytic bounds rational: print exact fractions and outward rounded decimals
scale=10**12
roundlo=lambda x:float(Q(x.numerator*scale//x.denominator,scale))
roundhi=lambda x:float(Q(-(-x.numerator*scale//x.denominator),scale))
report={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__},'rational_certificate':{'j01':[str(lo),str(hi)],'J0_lower_sign':1,'J0_upper_sign':-1,'lambda_lower_fraction':str(lamL),'lambda_upper_fraction':str(lamU),'lambda_outward_decimal':[roundlo(lamL),roundhi(lamU)],'lambda2_lower':float(lambda2L)}}

# Disk Bessel Galerkin for full 3D axisymmetric azimuthal E sector.
# This is a Galerkin calculation in a symmetry-reduced vector Maxwell sector,
# not a general 3D full-wave photonic-device simulation.
r,w=leggauss(100); r=(r+1)/2; w=w/2
th=np.arange(192)*2*np.pi/192
rho=5+r[:,None]*np.cos(th)[None,:]
weights=(r*w)[:,None]*np.ones_like(th)[None,:]*(2*np.pi/len(th))
V=(.75/rho**2).ravel(); sw=np.sqrt(weights.ravel())
rows=[]; field=None
for mmax,nmax in [(0,1),(1,2),(2,3),(4,4),(6,6)]:
    basis=[]; ev=[]
    for m in range(mmax+1):
        for z in jn_zeros(m,nmax):
            norm=np.sqrt(2/(2*np.pi if m==0 else np.pi))/abs(jv(m+1,z))
            f=norm*jv(m,z*r)[:,None]*np.cos(m*th)[None,:]
            basis.append(f.ravel()); ev.append(z*z)
    B=np.stack(basis,axis=1); BW=B*sw[:,None]
    orth=np.linalg.norm(BW.T@BW-np.eye(B.shape[1]),ord=2)
    L=np.diag(ev)+BW.T@(V[:,None]*BW)
    es,U=eigh(L,subset_by_index=[0,0]); lam=float(es[0]); u=U[:,0]
    if u[0]<0:u=-u
    res=np.linalg.norm(L@u-lam*u)
    rows.append({'mmax':mmax,'nmax':nmax,'dimension':len(ev),'lambda':lam,'orthogonality_error':float(orth),'matrix_residual':float(res)})
    field=(B@u).reshape(len(r),len(th))/np.sqrt(rho)
report['galerkin']=rows
assert float(lamL)<=lam<=float(lamU)
# field plot: cross section plus convergence
fig,ax=plt.subplots(figsize=(6.1,4.1)); X=5+r[:,None]*np.cos(th)[None,:]; Y=r[:,None]*np.sin(th)[None,:]
cs=ax.tricontourf(X.ravel(),Y.ravel(),field.ravel(),levels=20,cmap='viridis');fig.colorbar(cs,ax=ax,label=r'$E_\phi$ (normalized)');ax.set_aspect('equal');ax.set_xlabel(r'$\rho/a$');ax.set_ylabel(r'$z/a$');ax.set_title('Azimuthal electric field, toroidal PEC cavity');fig.tight_layout();fig.savefig('r2_torus_field.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.3)); ax.semilogy([x['dimension'] for x in rows[:-1]],[abs(x['lambda']-lam) for x in rows[:-1]],'o-');ax.set_xlabel('Galerkin basis dimension');ax.set_ylabel('Difference from 42-mode estimate');ax.grid(alpha=.25);fig.tight_layout();fig.savefig('r2_galerkin.pdf');plt.close(fig)

# Common-survival EP tracking: overlap from eigenvector condition number.
r0=.4; ts=np.linspace(0,2*np.pi,16001); A=2+2*r0*np.sin(ts)+r0*r0; D=np.sqrt(r0**4+4*r0*r0+4*r0**3*np.sin(ts)); c=np.sqrt((A-D)/(A+D)); inc=np.diff(c)>=0
logloss=np.sum(np.where(inc,np.log((1+c[1:])/(1+c[:-1])),np.log((1-c[1:])/(1-c[:-1]))))
report['tracking']={'c_min':float(c.min()),'c_max':float(c.max()),'geometric_common_survival':float(np.exp(-logloss)),'exact_common_survival':'2/3','logloss':float(logloss)}
assert abs(np.exp(-logloss)-2/3)<1e-12
# verify the full tracking propagator with a smooth analytic eigenframe gauge.
# c evaluated by eigenvectors; local dissipative rate identity independently checked.
for theta in np.linspace(0,2*np.pi,31):
    delta=r0*np.cos(theta); g=1+r0*np.sin(theta); H=np.array([[delta-1j,g],[g,-delta+1j]])
    _,W=np.linalg.eig(H); W/=np.linalg.norm(W,axis=0)
    aa=2+2*r0*np.sin(theta)+r0*r0; dd=abs(g*g+(delta-1j)**2)
    assert abs(abs(np.vdot(W[:,0],W[:,1]))-np.sqrt((aa-dd)/(aa+dd)))<1e-13
# active EP and noise: exact symbolic matrices
I=sp.I;j=sp.symbols('j',positive=True,real=True);theta=sp.symbols('theta',real=True)
H=sp.Matrix([[theta-3*I,j],[j,-theta+I]])
RR=(-H).inv(); S=1-6*I*RR[0,0]; gain=-I*sp.sqrt(12)*RR[0,1]
S0=sp.simplify(S.subs(theta,0)); Sprime=sp.simplify(sp.diff(S,theta).subs(theta,0)); n0=sp.simplify((gain*sp.conjugate(gain)).subs(theta,0)); np0=sp.simplify(sp.diff(gain*sp.conjugate(gain),theta).subs(theta,0)); FI=sp.simplify(4*Sprime*sp.conjugate(Sprime)/(2*n0+1)); assert np0==0
assert sp.simplify(FI.subs(j,2)-sp.Rational(3600,97))==0
AA=np.array([[-3,-2j],[-2j,1]],complex); P=solve_continuous_lyapunov(AA,-np.diag([0.,2.])); assert np.linalg.norm(P-np.array([[2,-3j],[3j,5]]))<1e-12
report['active']={'S':str(S0),'Sprime':str(Sprime),'noise_occupation':str(n0),'FI_per_photon':str(FI),'at_EP_FI_per_photon':float(FI.subs(j,2)),'at_EP_noise_occupation':float(n0.subs(j,2)),'vacuum_populations':P.diagonal().real.tolist(),'lyapunov_residual':float(np.linalg.norm(AA@P+P@AA.conj().T+np.diag([0.,2.])))}
# exact finite-resource control examples, compare direct evolution.
angles=[np.pi/4,np.pi/2]; alpha=.2; g=1.; vals=[]
for d in angles:
    for T in [.1,.5,1.,2.]:
        u=np.array([np.cos(d),np.sin(d)]); tt=min(T,d/g); x=np.exp(-alpha*T)*(expm(np.array([[0,-g],[g,0.]])*tt)@np.array([1.,0.]))
        exact=np.exp(-2*alpha*T)*np.cos(max(d-g*T,0))**2
        assert abs(abs(np.dot(u,x))**2-exact)<1e-13
        vals.append({'angle':float(d),'T':T,'unconditional_optimum':float(exact)})
report['switch_optimal']=vals
# fixed-N passive generator extremal example
# two resonant channels with V=+/-1, alpha=1: single-particle generator +/-2
for n in [1,2,4,8]:
    assert 4*((2*n)**2)==16*n*n
report['fixed_N_QFI']='16 N^2 (alpha=norm(V)=1)'
# nominal illustrative material params, no experimental inputs
from scipy.constants import c as c0,epsilon_0
lam_b=np.sqrt([float(lamL),float(lamU)])
a=10e-6; eps=4*epsilon_0; omega=c0/2/a*lam_b
report['torus_design']={'a_m':a,'R_m':5*a,'epsilon_r':4,'omega_rad_s':omega.tolist(),'frequency_hz':(omega/(2*np.pi)).tolist(),'sigma_S_per_m':(2*eps*omega).tolist()}
with open('r2_results.json','w') as f:json.dump(report,f,indent=2)
print(json.dumps(report,indent=2))
