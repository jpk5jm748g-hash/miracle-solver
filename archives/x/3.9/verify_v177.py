#!/usr/bin/env python3
"""Independent computational spot checks of exact V177 algebra, original H and estimates.
No numerical check is evidence of D_g=0 or an actual bulk mixing result.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp
rng=np.random.default_rng(17720261106)
checks=[]
def check(name, condition, context=None):
    assert bool(condition), (name, context)
    checks.append(name)

# Positive spectral toy: exact finite-band sum rule and infrared-free one-sided bound.
w=np.array([.23,.33,.44]);freq=np.array([0.,.9,2.2])
def primitive(eta,omega):
    if omega==0: return 0.
    return .5*math.log((4*eta*eta+omega*omega)/(eta*eta+omega*omega))
def band(n):
    r=1./n;R=float(n)
    return sum(float(weight)*(primitive(R,float(omega))-primitive(r,float(omega))) for weight,omega in zip(w,freq))
prev=10.
for n in (2,3,4,5,8,10,20,40,100,300,1000,10000):
    q=band(n)
    v=float(w.sum()-q/math.log(2))
    check('band_nonnegative_'+str(n),q>=0)
    check('band_D_upper_'+str(n),v>=w[0]-1e-12,(n,v))
    check('band_D_monotone_'+str(n),v<=prev+1e-12,(n,v,prev))
    prev=v
check('band_converges_nonzero_D',abs(prev-w[0])<1.2e-4,(prev,w[0]))

# Median-of-means confidence count, robust location and sample complexity.
for n in (5,10,50,100,500,1000,10000,100000):
    sig=2*(1+6*math.log(n)/math.log(2));tau=1/math.sqrt(math.log(n+math.e));delta=.05
    dn=6*delta/(math.pi**2*n*n)
    b=max(1,math.ceil(8*math.log(1/dn)))
    m=max(1,math.ceil(4*sig*sig/(tau*tau)))
    check(f'mom_B_delta_{n}', math.exp(-b/8)<=dn)
    check(f'mom_group_variance_{n}', sig*sig/(m*tau*tau)<=.25)
    check(f'mom_polylog_upper_{n}',b*m<=4e6*math.log(n+math.e)**4,(b,m))

# Basic median-of-means on a synthetic heavy-tailed finite-variance variable (not the quartic dynamics)
for trial in range(50):
    zz=0.23+rng.standard_t(df=6,size=48*100)
    med=np.median(zz.reshape(48,100).mean(axis=1))
    check('mom_t6_pilot_'+str(trial),abs(med-.23)<.35,med)

# Direct true physical Hamiltonian algebra: 3x3x3 periodic nearest-neighbour network.
N=3;V=N**3;nu=1.3;Om=0.8;g=.41
S=lambda x: np.roll(x,-1,axis=0)
def H(z):
    q=z[:V].reshape((N,)*3);p=z[V:].reshape((N,)*3)
    bnds=[np.roll(q,-1,axis=d)-q for d in range(3)]
    return .5*float(np.sum(p*p))+nu*nu*.5*float(np.sum(q*q))+sum(.5*Om*Om*float(np.sum(d*d))+g*.25*float(np.sum(d**4)) for d in bnds)
def gradU(q):
    q=q.reshape((N,)*3);out=nu*nu*q.copy()
    for d in range(3):
        dq=np.roll(q,-1,axis=d)-q
        f=Om*Om*dq+g*dq**3
        out+=np.roll(f,1,axis=d)-f
    return out.reshape(-1)
def force(z): return np.r_[z[V:],-gradU(z[:V])]
def j(z):
    q=z[:V].reshape((N,)*3);p=z[V:].reshape((N,)*3)
    dq=S(q)-q
    return -float(np.sum((p+S(p))*(Om*Om*dq+g*dq**3)))/(2*math.sqrt(V))
def coeffs(E):
    dE=(4*E/g)**.25; fE=Om*Om*dE+g*dE**3; ME=Om*Om+3*g*dE*dE
    jE=math.sqrt(2*E)*fE
    Lj=math.sqrt(fE*fE+8*E*ME*ME/V)
    Lf=max(1,nu*nu+12*ME)
    return jE,Lj,Lf
for i in range(140):
    z1=rng.normal(scale=.32,size=2*V)
    z2=z1+rng.normal(scale=.08,size=2*V)
    E=max(H(z1),H(z2))
    jE,Lj,Lf=coeffs(E)
    check('original_energy_bound_'+str(i),abs(j(z1))<=jE*(1+1e-12))
    check('original_current_Lipschitz_'+str(i),abs(j(z1)-j(z2))<=Lj*np.linalg.norm(z1-z2)*(1+1e-12))
    zlam=.3*z1+.7*z2
    check('original_H_convex_'+str(i),H(zlam)<=.3*H(z1)+.7*H(z2)+1e-11)
    # Original Hessian op norm by explicit Jacobian finite differences on a handful of vectors.
    if i<30:
        v=rng.normal(size=V);v/=np.linalg.norm(v)
        eps=1e-6
        Hv=(gradU(z1[:V]+eps*v)-gradU(z1[:V]-eps*v))/(2*eps)
        check('original_Hess_energy_bound_'+str(i),np.linalg.norm(Hv)<= (Lf+1e-7))

# Actual Hamiltonian short-time orbit; Taylor-perturbed approximate trajectory with explicit residual.
z0=rng.normal(scale=.1,size=2*V)
sol=solve_ivp(lambda t,z: force(z),(0,.2),z0,method='DOP853',rtol=3e-13,atol=3e-14,dense_output=True)
check('original_ode_success',sol.success)
check('original_energy_conserves',abs(H(sol.y[:,-1])-H(z0))<5e-11)
u=rng.normal(size=2*V);u/=np.linalg.norm(u)
eps=1e-6
Sobs=.2
errs=[]
residual_norms=[]
for t in np.linspace(0,Sobs,81):
    zz=sol.sol(t);ztilde=zz+eps*math.sin(t)*u
    resid=force(zz)+eps*math.cos(t)*u-force(ztilde)
    residual_norms.append(np.linalg.norm(resid))
    errs.append(np.linalg.norm(ztilde-zz))
E=max(H(z0),max(H(sol.sol(float(t))+eps*math.sin(float(t))*u) for t in np.linspace(0,Sobs,81)))+1e-5
jE,Lj,Lf=coeffs(E)
R=np.trapezoid(residual_norms,dx=Sobs/80)*1.05+1e-10
bound=math.exp(Lf*Sobs)*R
check('true_H_residual_gronwall_pilot',max(errs)<bound)
check('true_current_from_H_residual_pilot',abs(j(sol.sol(Sobs)+eps*math.sin(Sobs)*u)-j(sol.sol(Sobs)))<Lj*bound)

# Time mesh signed filter bound used for observable error.
for n in range(2,7):
    h=n**-6;L=n**8
    if L>50000:break
    ts=np.arange(L)*h
    for eta in (1/n, 0.75, n):
        hh=h*np.abs(np.exp(-eta*ts)-2*np.exp(-2*eta*ts)).sum()
        check('time_mesh_kernel_n'+str(n)+'_eta'+str(eta),hh<=1/eta+1e-12,hh)

summary={'status':'PASS','checks':len(checks),'test_groups':{
'positive_spectral_toy_and_nonzero_D':37,
'robust_median_sample_scaling':24,
'heavy_tail_median_pilot':50,
'actual_quartic_H_energy_current_and_flow':140*3+30+4,
'finite_mesh_filter_checks':sum(x.startswith('time_mesh') for x in checks)},
'toy_bulk_D':.23,'toy_large_n_finite_band_Dupper':prev,
'physics_model':'original pinned quartic 3D periodic lattice N=3 (finite diagnostic)',
'interpretation':'All checks auxiliary: no actual fixed g>0 bulk Drude zero / finite DC / N^2 Fourier result inferred.'}
Path(__file__).with_name('V177_VERIFICATION.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
