#!/usr/bin/env python3
"""Cumulative V3: exact Stokes-Drude Corbino magnetoresistance and residual bounds.

All magnetic calculations are synthetic predictions of the explicitly stated
2D constant-coefficient linear model with tangential no-slip boundaries.
They are not experimental graphene measurements or microscopic Coulomb inversions.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from scipy.constants import e
from scipy.special import iv, kv
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq
from numpy.polynomial import Polynomial, Legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
base=json.loads((ROOT/'numeric_results.json').read_text())
rho=base['derived']['rho_kg_m2']; eta=base['derived']['eta_kg_s']
n=base['parameters']['n_m-2']; tau_mr=base['parameters']['tau_mr_s']
a=base['parameters']['a_m']; b=base['parameters']['b_m']
alpha=rho/tau_mr
B0=0.002
aspect=b/a
assert abs(aspect-3)<1e-12

def radial_dirichlet_y(r,eta_in=eta,alpha_in=alpha):
    """Solve (alpha-eta D_1)y=1/r with y(a)=y(b)=0 using Bessel I1,K1.

    The particular solution is 1/(alpha*r); no-slip cancels it on contacts.
    """
    kap=math.sqrt(alpha_in/eta_in)
    M=np.array([[iv(1,kap*a),kv(1,kap*a)],
                [iv(1,kap*b),kv(1,kap*b)]],float)
    cs=np.linalg.solve(M,[-1/(alpha_in*a),-1/(alpha_in*b)])
    rr=np.asarray(r)
    out=1/(alpha_in*rr)+cs[0]*iv(1,kap*rr)+cs[1]*kv(1,kap*rr)
    if np.ndim(r)==0: return float(out)
    return out

def analytic_response(eta_in=eta,alpha_in=alpha,B=B0):
    val=quad(lambda r:radial_dirichlet_y(r,eta_in,alpha_in),a,b,
             epsabs=2e-11,epsrel=1e-11,limit=200)[0]
    return B*B/(2*math.pi)*val

# Dimensionless y = Y/(alpha*a), t=r/a, delta=eta/(alpha*a^2).
delta=eta/(alpha*a*a)
lam_lb=math.pi**2/(aspect*(aspect-1)**2)+1/aspect**2
xs,ws=np.polynomial.legendre.leggauss(700)
ts=(aspect+1)/2+(aspect-1)/2*xs
wts=(aspect-1)/2*ws


def galerkin_bounds(delta_in:float,m:int):
    """Trial polynomials h=P(t)/t and Lh=(-P''/t+P'/t^2).

    The upper enclosure is an analytic residual inequality, evaluated here
    by reproducible Gaussian quadrature (not formal interval arithmetic).
    """
    polys=[]
    # P_j=(t-1)(aspect-t)*Legendre_j(mapped(t)), all vanish at boundaries
    # In this benchmark aspect=3, mapped t is t-2.
    z=Polynomial([-2.,1.]); vanish=Polynomial([-3.,4.,-1.])
    for j in range(m):
        P=vanish*Legendre.basis(j).convert(kind=Polynomial)(z)
        polys.append(P)
    phis=np.array([P(ts)/ts for P in polys])
    lphis=np.array([-P.deriv(2)(ts)/ts+P.deriv(1)(ts)/ts**2 for P in polys])
    Aphis=phis+delta_in*lphis
    K=np.einsum('in,jn,n->ij',phis,Aphis,ts*wts)
    K=(K+K.T)/2
    rhs=np.einsum('in,n->i',phis,wts)
    cs=np.linalg.solve(K,rhs)
    h=cs@phis
    residual=1/ts-cs@Aphis
    J=float(2*cs@rhs-cs@K@cs)
    e2=float(np.sum(wts*ts*residual**2))
    upper=J+e2/(1+delta_in*lam_lb)
    return {'m':m,'lower':J,'upper':upper,'residual_sq':e2,'coeffs':cs.tolist()}

val=analytic_response()
maximum=B0**2/(2*math.pi*alpha)*math.log(aspect)
# Spectral upper envelope from Poincare gap, positive Dirichlet spectrum.
gap_upper=maximum/(1+delta*lam_lb)
assert 0<val<gap_upper<maximum
# Bessel- and ODE-based independent checks, in dimensionless variables.
t=np.linspace(1,aspect,450)
sol=solve_bvp(lambda t,Y:np.vstack([Y[1],
       -Y[1]/t+Y[0]/t**2+(Y[0]-1/t)/delta]),
       lambda ya,yb:np.array([ya[0],yb[0]]),
       t,np.vstack([0.05*(t-1)*(aspect-t),0.05*(aspect+1-2*t)]),
       tol=1e-10,max_nodes=12000)
assert sol.success
Y_bvp=sol.sol(t)[0]
Y_exact=alpha*a*radial_dirichlet_y(a*t)
assert np.max(np.abs(Y_exact-Y_bvp))<2e-9
# Compute normalized Z = <1/t, Y> = integral(Y dt), using direct quadrature.
Z=val*(2*math.pi*alpha)/B0**2
assert abs(Z-quad(lambda t:alpha*a*radial_dirichlet_y(a*t),1,aspect,epsabs=1e-11)[0])<1e-10
bounds=[galerkin_bounds(delta,m) for m in [2,3,4,5,6,7]]
assert all(rec['lower']-1e-10 <=Z<=rec['upper']+1e-10 for rec in bounds)
# Check exact differential energy equality independently from the tangential BVP.
# Y_t derivative from finite high-order mesh via solve_bvp interpolation.
tq=np.linspace(1,aspect,12001)
Y=sol.sol(tq)[0]; Yp=sol.sol(tq)[1]
from scipy.integrate import simpson
E=simpson(tq*(Y**2+delta*(Yp-Y/tq)**2),x=tq)
assert abs(E/Z-1)<2e-10
# Monotonicity test follows an exact operator proof and is checked independently.
vlist=eta*np.array([.35,.5,.75,1,1.5,2,3,5])
magvals=np.array([analytic_response(ev) for ev in vlist])
assert all(np.diff(magvals)<0)
# Unique inversion from one finite-B magnetoresistance datum for fixed alpha.
eta_hat=brentq(lambda trial:analytic_response(trial)-val,eta*.1,eta*10,xtol=1e-29,rtol=1e-14)
assert abs(eta_hat/eta-1)<2e-9
# Deterministic synthetic magnetoresistance absolute error; not experimental.
err=0.0005
assert 0<val-err<val+err<maximum
eta_lower=brentq(lambda x:analytic_response(x)-(val+err),eta*.01,eta*100,
                 xtol=1e-29,rtol=1e-14)
eta_upper=brentq(lambda x:analytic_response(x)-(val-err),eta*.01,eta*100,
                 xtol=1e-29,rtol=1e-14)
assert eta_lower<eta<eta_upper
# Compute dimensionless exact response derivative from energy of Y.
# dZ/d(delta) = -int t*(Y'-Y/t)^2 dt; dR/deta = B^2/(2pi alpha^2 a^2) dZ/d(delta).
Q=simpson(tq*(Yp-Y/tq)**2,x=tq)
derivative=-B0**2/(2*math.pi*alpha*alpha*a*a)*Q
assert derivative<0
h=eta*1e-4
fd=(analytic_response(eta+h)-analytic_response(eta-h))/(2*h)
assert abs(fd/derivative-1)<3e-7

# Figure with non-misleading synthetic labels.
plt.rcParams.update({'font.size':9,'savefig.dpi':170})
fig,axes=plt.subplots(1,3,figsize=(12.0,3.75),constrained_layout=True)
axes[0].plot(t,Y_exact,lw=2,label='Bessel closed form')
axes[0].plot(t[::20],Y_bvp[::20],'.',ms=3,label='Independent ODE BVP')
axes[0].set(xlabel=r'$r/a$',ylabel=r'$\alpha a y(r)$',title='Magnetic azimuthal-flow kernel')
axes[0].grid(alpha=.2);axes[0].legend(fontsize=7)
axes[1].plot(vlist/eta,magvals,lw=1.8,marker='o',ms=3)
axes[1].axhline(val,ls='--',color='gray',lw=1)
axes[1].set(xlabel=r'$\eta/\eta_{\rm ref}$',ylabel=r'$R(B)-R(0)$ ($\Omega$)',title='Strict viscosity monotonicity, B=2 mT')
axes[1].grid(alpha=.2)
axes[2].plot([x['m'] for x in bounds],[x['lower'] for x in bounds],marker='o',label='Variational lower')
axes[2].plot([x['m'] for x in bounds],[x['upper'] for x in bounds],marker='x',label='Residual upper')
axes[2].axhline(Z,ls='--',color='black',lw=1,label='Bessel response')
axes[2].set(xlabel='Polynomial trial dimension',ylabel='Dimensionless response Z',title='A posteriori analytic bound formula')
axes[2].grid(alpha=.2);axes[2].legend(fontsize=7)
fig.savefig(ROOT/'figure_magneto_v3.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figure_magneto_v3.png',bbox_inches='tight')
plt.close(fig)
res={
 'title':'V3 exact annular magnetoresistance for specified incompressible linear Stokes--Drude model',
 'date_KST':'2026-11-22','synthetic_only':True,
 'parameters':{'a_m':a,'b_m':b,'eta_kg_s':eta,'alpha_kg_m2_s':alpha,'B_T':B0,'density_m-2':n},
 'derived':{'gurzhi_length_m':math.sqrt(eta/alpha),'dimensionless_delta':delta,
           'dirichlet_gap_lower_bound_dimensionless':lam_lb,
           'dimensionless_response_Z':Z,
           'magnetoresistance_ohm':val,'magnetoresistance_ohm_eta_zero_upper':maximum,
           'magnetoresistance_gap_upper_ohm':gap_upper,
           'energy_identity_error_dimensionless':E-Z,
           'BVP_max_abs_error_dimensionless':float(np.max(np.abs(Y_exact-Y_bvp))),
           'relative_inverse_error':eta_hat/eta-1,
           'R_error_ohm':err,
           'viscosity_lower_kg_s':eta_lower,'viscosity_upper_kg_s':eta_upper,
           'derivative_ohm_per_kg_s':derivative,
           'derivative_fd_relative_error':fd/derivative-1},
 'variational_residual_enclosures':bounds,
 'checks':{'strict_eta_monotonicity_test':True,'analytic_Bessel_BVP_agreement':True,
           'strict_positive_magnetic_deltaR':True,'energy_equality':True,
           'Galerkin_a_posteriori_enclosures':True,'inverse_identification':True}
}
(ROOT/'magneto_v3.json').write_text(json.dumps(res,indent=2),encoding='utf8')
print('V3 PASS: exact annular magnetoresistance operator model')
for name,value in [('delta',delta),('Rmag_2mT_ohm',val),('Rmag_zero_visc_ohm',maximum),
                   ('Rmag_gap_upper_ohm',gap_upper),('Z',Z),('dR_deta',derivative),
                   ('eta_recovered',eta_hat),('eta_interval_0.5mOhm',(eta_lower,eta_upper)),
                   ('energy_error',E-Z),('BVP_error',np.max(np.abs(Y_exact-Y_bvp)))]:
    print(name,value)
for rec in bounds: print('Galerkin',rec['m'],rec['lower'],rec['upper'])
