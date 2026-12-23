#!/usr/bin/env python3
"""V4 model diagnostics, not a specialist Maxwell solver or interval certification."""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.constants import c, hbar, m_e, e, epsilon_0
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar
from scipy.special import erfc
import mpmath as mp
mp.mp.dps=65
M=mp.mpf('510998.95'); hc=mp.mpf('197.3269804')
P=lambda K: mp.sqrt(K*(2*M+K))
rows=[]
for kin in [10,100,1000,200000]:
    Q=P(kin)-P(kin-1); q=float(Q/hc)*1e9; w=e/hbar; chi=math.sqrt(q*q-(w/c)**2)
    nD=2*epsilon_0*w*w*m_e/(e*e*chi)
    A=mp.mpf(str(hbar*hbar*q*q/(2*m_e*e))) # energy / 1 eV
    B=mp.mpf(str(hbar*hbar*q*math.sqrt(2*math.pi*nD)/(m_e*e)))
    assert A+B<1
    # exact filled-disk integral divided by its leading high-frequency value
    def ratio(x):
        u=B*B*x; cm=1-A; cp=1+A
        return x/A*(1/(cm+mp.sqrt(cm*cm-u))-1/(cp+mp.sqrt(cp*cp-u)))
    lo=mp.mpf(0); hi=mp.mpf(1)
    for _ in range(200):
        mid=(lo+hi)/2
        if ratio(mid)<1:lo=mid
        else:hi=mid
    x=(lo+hi)/2
    # Direct 1D integration of the projected filled disk independently of closed form
    aa=float(A); bb=float(B*mp.sqrt(x))
    independent=float(x)/math.pi/aa*quad(lambda t: math.sqrt(max(0,1-t*t))*(2*aa/((1-bb*t)**2-aa*aa)),-1,1,epsabs=1e-12,epsrel=1e-12)[0]
    assert abs(independent-1)<1e-10
    lower=1-(A+B)**2
    assert lower<=x<=1
    sigma=.2/chi; bfield=hbar/(2*e*sigma*sigma)
    p1=P(kin-1)
    landau=float(mp.sqrt(M*M+p1*p1+mp.mpf(str(2*e*hbar*bfield*c*c/e**2)))-mp.sqrt(M*M+p1*p1))
    # The latter is the exact positive-energy Dirac Landau gap in a uniform axial B.
    rows.append(dict(K_eV=kin,decay_nm=1e9/chi,drude_density_m2=nD,nonlocal_density_m2=nD*float(x),density_ratio=float(x),analytic_ratio_lower=float(lower),particle_hole_edge_over_w=float(A+B*mp.sqrt(x)),quadrature_error=abs(independent-1),sigma_nm=sigma*1e9,B_tesla=bfield,landau_gap_eV=landau,crossing_probability=.5*erfc(1/(math.sqrt(2)*.2))))
# Exact controlled swap in a passive Markov pair, plus bounded release.
def swap(g,ge,ki):
    a=(ge+ki)/4; d=g*g-(ge-ki)**2/16
    if d>1e-14:
        om=math.sqrt(d); t=math.atan2(om,a)/om; v=g/om*math.exp(-a*t)*math.sin(om*t)
    elif d< -1e-14:
        nu=math.sqrt(-d); t=math.atanh(nu/a)/nu; v=g/nu*math.exp(-a*t)*math.sinh(nu*t)
    else:
        t=1/a; v=g*t*math.exp(-a*t)
    return t,v*v
swaps=[]
for ge,ki in [(0,0),(.01,.01),(.01,.1),(.1,.1),(5,.1), (4.1,.1)]:
    g=1.; t,p=swap(g,ge,ki)
    matrix=np.array([[-ge/2,-1j*g],[-1j*g,-ki/2]])
    out=solve_ivp(lambda t,y:matrix@y,[0,t],np.array([1+0j,0j]),rtol=2e-12,atol=2e-14)
    err=abs(abs(out.y[1,-1])**2-p); assert err<1e-10
    kmax=10; T=1
    prelease=kmax/(kmax+ki)*(-math.expm1(-(kmax+ki)*T))
    swaps.append(dict(gamma_over_g=ge,kappa_i_over_g=ki,swap_time_g=t,swap_probability=p,release_probability=prelease,total_probability=p*prelease,mean_qubit_fidelity=(3+p*prelease+2*math.sqrt(p*prelease))/6,ode_error=err))
# Shaped pulse: exact 3-level test of a general averaging bound, angular units.
V=np.array([[0,1,0],[1,0,0],[0,0,0]],complex)
W=np.array([[0,0,0],[0,0,math.sqrt(2)],[0,math.sqrt(2),0]],complex)
H0=np.diag([0,0,1.]); X=np.zeros((3,3),complex)
for j in range(3):
    for k in range(3):
        if H0[j,j]!=H0[k,k]: X[j,k]=W[j,k]/(1j*(H0[j,j]-H0[k,k]))
xnorm=np.linalg.norm(X,2); vnorm=np.linalg.norm(V,2); wnorm=np.linalg.norm(W,2)
pulses=[]
for T in [30,100,300,1000]:
    g=lambda t: math.pi/(2*T)*(1-math.cos(2*math.pi*t/T))
    y=solve_ivp(lambda t,y:-1j*(H0+g(t)*(V+W))@y,[0,T],np.array([1+0j,0j,0j]),rtol=1e-10,atol=1e-12,max_step=1).y[:,-1]
    target=np.array([0j,-1j,0j]); err=np.linalg.norm(y-target)
    bound=xnorm*(2*math.pi/T+(2*vnorm+wnorm)*3*math.pi**2/(8*T))
    assert err<=bound+1e-8
    pulses.append(dict(T_delta=T,probability=abs(y[1])**2,state_error=err,analytic_state_bound=bound))
# Small Fourier Galerkin diagnostics of the classical extended-charge equations.
# Dimensionless c=epsilon0=1, T^3 period 2pi, two unit-mass extended charges.
vol=(2*math.pi)**3; sigma=1.; charges=np.array([.2,-.2]); r0=np.array([[.3,.5,.8],[2.0,2.3,1.9]]); p0=np.array([[.1,.2,.3],[-.15,.05,.1]])
fields=[]; previous=None
for cutoff in [1,2,3]:
    k=np.array([(a,b,d) for a in range(-cutoff,cutoff+1) for b in range(-cutoff,cutoff+1) for d in range(-cutoff,cutoff+1)],float)
    N=len(k); kk=np.sum(k*k,axis=1); f=np.exp(-sigma*sigma*kk/2); mask=kk>0
    rho=f/vol*(charges@np.exp(-1j*r0@k.T)); E=np.zeros((N,3),complex); Bf=np.zeros_like(E)
    E[mask]=-1j*k[mask]*rho[mask,None]/kk[mask,None]
    # A real transverse standing wave, both conjugate coefficients retained.
    for i,kv in enumerate(k):
        if np.array_equal(np.abs(kv),[1,0,0]):E[i,1]=.002
    y0=np.concatenate([r0.ravel(),p0.ravel(),E.ravel(),Bf.ravel()]).astype(complex)
    def parts(y):return y[:6].real.reshape(2,3),y[6:12].real.reshape(2,3),y[12:12+3*N].reshape(N,3),y[12+3*N:].reshape(N,3)
    def rhs(t,y):
        r,p,E,Bf=parts(y); v=p/np.sqrt(1+np.sum(p*p,axis=1))[:,None]
        phase=np.exp(1j*r@k.T)*f
        J=(phase.conj().T@(charges[:,None]*v))/vol
        force=charges[:,None]*((phase@E).real+np.cross(v,(phase@Bf).real))
        return np.concatenate([v.ravel(),force.ravel(),(1j*np.cross(k,E*0+Bf)-J).ravel(),(-1j*np.cross(k,E)).ravel()])
    def diagnostics(y):
        r,p,E,Bf=parts(y); rho=f/vol*(charges@np.exp(-1j*r@k.T))
        energy=np.sum(np.sqrt(1+np.sum(p*p,axis=1))-1)+vol/2*(np.sum(abs(E)**2)+np.sum(abs(Bf)**2))
        gauss=max(np.max(abs(1j*np.sum(k*E,axis=1)-rho)),np.max(abs(1j*np.sum(k*Bf,axis=1))))
        return energy,gauss
    sol=solve_ivp(rhs,[0,1.5],y0,rtol=3e-10,atol=2e-12,max_step=.05,t_eval=np.linspace(0,1.5,16))
    assert sol.success
    checks=np.array([diagnostics(v) for v in sol.y.T]); energy_error=np.max(abs(checks[:,0]-checks[0,0])); gauss_error=np.max(checks[:,1]); assert energy_error<1e-8 and gauss_error<1e-8
    end=sol.y[:12,-1].real; diff=None if previous is None else float(np.linalg.norm(end-previous)); previous=end
    fields.append(dict(cutoff=cutoff,modes=N,energy_initial=checks[0,0],max_energy_residual=energy_error,max_gauss_residual=gauss_error,particle_difference_previous=diff))
# Detector-aware Fisher information: independent scalar maximization.
metrology=[]
for a,d,b,Vc in [(1,1,0,1),(.5,1,0,1),(.5,.8,.05,.9),(.1,.7,.2,.8),(.9,.5,.1,.7)]:
    A=d+b; B=d*a*a+b; s=math.sqrt(A)/(math.sqrt(A)+math.sqrt(B))
    fisher=lambda x:4*d*d*Vc*Vc*a*a*x*(1-x)/(d*(1-x+a*a*x)+b)
    exact=4*d*d*Vc*Vc*a*a/(math.sqrt(A)+math.sqrt(B))**2
    opt=minimize_scalar(lambda x:-fisher(x),bounds=(0,1),method='bounded',options={'xatol':1e-13})
    err=max(abs(fisher(s)-exact),abs(opt.fun+exact)); assert err<1e-11
    metrology.append(dict(a=a,detector=d,false_count=b,visibility=Vc,s_opt=s,Fisher=exact,error=err))
# Uniform release envelope, one example of exact rate-bound synthesis.
ki=.1; kmax=10.; Tr=1.
I=lambda t:math.expm1(ki*t)/ki/Tr
R=kmax/(math.exp(ki*Tr)/Tr+kmax*I(Tr))
rate=lambda t:R*math.exp(ki*t)/Tr/(1-R*I(t))
S=solve_ivp(lambda t,y:-(ki+rate(t))*y,[0,Tr],[1.],rtol=1e-11,atol=1e-13,dense_output=True)
tt=np.linspace(0,Tr,201); release_err=max(abs(rate(t)*S.sol(t)[0]-R/Tr) for t in tt)
assert release_err<1e-8 and abs(rate(Tr)-kmax)<1e-10
result=dict(status='PASS: local diagnostics only',versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),nonlocal_sheet_and_guide=rows,switched_pair=swaps,shaped_pulse=pulses,periodic_maxwell_lorentz=fields,detector_metrology=metrology,uniform_release=dict(probability=R,max_rate=rate(Tr),max_density_error=release_err))
Path(__file__).with_name('verification_v4.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
