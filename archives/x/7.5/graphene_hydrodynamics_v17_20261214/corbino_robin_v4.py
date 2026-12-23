#!/usr/bin/env python3
"""V4: finite-friction Corbino magnetoresistance, inverse and power ledger.

Only the finite-density, constant-coefficient 2D linear Stokes--Drude model.
No real measurement or parameter-free microscopic graphene Coulomb inversion.
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq
from scipy.special import iv, kv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR = Path(__file__).resolve().parent
base = json.loads((DIR / 'numeric_results.json').read_text())
alpha0 = base['derived']['rho_kg_m2']/base['parameters']['tau_mr_s']
eta0 = base['derived']['eta_kg_s']
a = base['parameters']['a_m']
b = base['parameters']['b_m']
R = b/a
B = 0.002
lambda0 = eta0/(0.5*a) # friction coefficient, held fixed in viscosity scan

# y(r)=Y(t)/(alpha*a), t=r/a; delta=eta/(alpha*a*a), beta=lambda/(alpha*a).
# (1+delta L_1)Y=1/t, s*delta*(Y'-Y/t)+beta Y=0 at t=1,R.
def model(delta, beta_a, beta_b):
    k = 1.0 / math.sqrt(delta)
    def f(t):
        t = float(t)
        return iv(1,k*t), kv(1,k*t)
    def strain_basis(t):
        t = float(t)
        return k*iv(0,k*t)-2*iv(1,k*t)/t, -k*kv(0,k*t)-2*kv(1,k*t)/t
    M = []
    v = []
    for t,s,beta in ((1.,-1.,beta_a),(R,1.,beta_b)):
        F1,F2 = f(t)
        G1,G2 = strain_basis(t)
        M.append([s*delta*G1+beta*F1,s*delta*G2+beta*F2])
        v.append(-s*delta*(-2/t**2)-beta/t)
    coeff = np.linalg.solve(np.asarray(M),np.asarray(v))
    def Y(t):
        t = np.asarray(t,dtype=float)
        return 1/t+coeff[0]*iv(1,k*t)+coeff[1]*kv(1,k*t)
    def Yp(t):
        t = np.asarray(t,dtype=float)
        return -1/t**2 + coeff[0]*(k*iv(0,k*t)-iv(1,k*t)/t) \
               + coeff[1]*(-k*kv(0,k*t)-kv(1,k*t)/t)
    return Y,Yp,coeff

def response(eta=eta0, alpha=alpha0, lambda_a=lambda0,lambda_b=lambda0, B_in=B):
    delta=eta/(alpha*a*a)
    b1=lambda_a/(alpha*a); b2=lambda_b/(alpha*a)
    Y,Yp,_=model(delta,b1,b2)
    Z=quad(lambda t:float(Y(t)),1,R,epsabs=4e-12,epsrel=1e-12)[0]
    return B_in**2/(2*math.pi*alpha)*Z

def plateaufixed(alpha=alpha0,lambda_a=lambda0,lambda_b=lambda0):
    A=(b*b-a*a)/2
    den=alpha*(b**4-a**4)/4+lambda_a*a**3+lambda_b*b**3
    return B**2/(2*math.pi)*A**2/den

def checkcase(eta=eta0, alpha=alpha0, lambda_a=lambda0, lambda_b=lambda0):
    delta=eta/(alpha*a*a)
    beta_a=lambda_a/(alpha*a); beta_b=lambda_b/(alpha*a)
    Y,Yp,_=model(delta,beta_a,beta_b)
    Z=quad(lambda t:float(Y(t)),1,R,epsabs=1e-11,epsrel=1e-11)[0]
    Q=quad(lambda t:float(t*(Yp(t)-Y(t)/t)**2),1,R,epsabs=1e-11)[0]
    N=quad(lambda t:float(t*Y(t)**2),1,R,epsabs=1e-11)[0]
    S=beta_a*float(Y(1))**2+beta_b*R*float(Y(R))**2
    err=abs(Z-(N+delta*Q+S))
    bc_a=-delta*(Yp(1)-Y(1))+beta_a*Y(1)
    bc_b=delta*(Yp(R)-Y(R)/R)+beta_b*Y(R)
    assert err<2e-10,(err,Z)
    assert abs(bc_a)<1e-10 and abs(bc_b)<1e-10
    # independent finite-difference (collocation) boundary-value solver
    t=np.linspace(1,R,220)
    guess=np.vstack([0.1+0*t,0*t])
    sol=solve_bvp(lambda t,W:np.vstack((W[1],-W[1]/t+W[0]/t**2+(W[0]-1/t)/delta)),
                  lambda wa,wb:np.array((-delta*(wa[1]-wa[0])+beta_a*wa[0],
                                         delta*(wb[1]-wb[0]/R)+beta_b*wb[0])),
                  t,guess,tol=1e-11,max_nodes=30000)
    assert sol.success,sol.message
    nodes=np.linspace(1,R,600)
    deviation=np.max(np.abs(sol.sol(nodes)[0]-Y(nodes)))
    assert deviation<5e-9,deviation
    return dict(delta=delta,beta_a=beta_a,beta_b=beta_b,
                Z=Z,magnetoresistance_ohm=B*B/(2*math.pi*alpha)*Z,
                kinetic_drag=N,bulk_shear=delta*Q,
                boundary_friction=S,energy_error=err,
                bvp_deviation=deviation,
                Y_a=float(Y(1)), Y_b=float(Y(R)),
                dZ_ddelta_fixed_beta=-Q)

ref=checkcase()
print('Reference fixed-friction finite slip:',ref)
# Prove with analytic order plus scan for representative values.
deltas=np.geomspace(0.03,500,45)
def Zdelta(delta,beta_a,beta_b):
    Y,_,_=model(delta,beta_a,beta_b)
    return quad(lambda t:float(Y(t)),1,R,epsabs=2e-10,epsrel=1e-10)[0]
friction_Z=np.array([Zdelta(d,lambda0/(alpha0*a),lambda0/(alpha0*a)) for d in deltas])
# Fixed slip length ell=a/2: beta_i=delta/(ell/a)=2delta.
slip_Z=np.array([Zdelta(d,2*d,2*d) for d in deltas])
no_slip_Z=np.array([Zdelta(d,2.e7,2.e7) for d in deltas])
assert np.all(np.diff(friction_Z)<1e-8)
assert np.all(np.diff(slip_Z)<1e-8)
assert np.all(np.diff(no_slip_Z)<1e-8)
plateau_Z=plateaufixed()*2*math.pi*alpha0/B**2
assert abs(plateau_Z-16/76)<5e-15
assert friction_Z[-1] >plateau_Z
assert friction_Z[-1]-plateau_Z<0.012 # finite eta convergence

# Exact differential identity for fixed friction: dZ/d(delta)=-Q.
h=1e-4
Zp=Zdelta(1+h,2,2)
Zm=Zdelta(1-h,2,2)
assert abs((Zp-Zm)/(2*h)-ref['dZ_ddelta_fixed_beta'])<2e-7
# Boundary-friction derivatives: dZ/d beta_i = -t_i * Y(t_i)**2.
Yref,_,_=model(1,2,2)
dbeta_a=(Zdelta(1,2+h,2)-Zdelta(1,2-h,2))/(2*h)
dbeta_b=(Zdelta(1,2,2+h)-Zdelta(1,2,2-h))/(2*h)
assert abs(dbeta_a+float(Yref(1))**2)<2e-8
assert abs(dbeta_b+R*float(Yref(R))**2)<2e-8
# Quadratic B dependence: it cannot break the independent-parameter
# identifiability degeneracy in a B-independent-coefficient linear model.
assert abs(response(B_in=B*3)/response(B_in=B)-9)<1e-10

# Inverse: include bounded alpha and contact friction, plus a field-difference error.
obs=ref['magnetoresistance_ohm']; errR=0.0005
alpha_lo,alpha_hi=alpha0*.98,alpha0*1.02
lambda_lo,lambda_hi=lambda0*.98,lambda0*1.02
# For any fixed eta, F(alpha_hi,lambda_hi) <= Ftrue <= F(alpha_lo,lambda_lo).
def invert(target,alp,lam):
    high0=B**2/(2*math.pi*alp)*math.log(R)
    lowinf=plateaufixed(alp,lam,lam)
    if not lowinf<target<high0:
        return None
    return brentq(lambda et:response(et,alp,lam,lam)-target,
                  eta0*.001,eta0*10000,xtol=1e-30,rtol=1e-12)
# lower/upper identified by operator ordering, subject to interval existence
lo=invert(obs+errR,alpha_hi,lambda_hi)
hi=invert(obs-errR,alpha_lo,lambda_lo)
assert lo is not None and hi is not None and lo <eta0<hi,(lo,hi)
print('Inverse interval:',lo,eta0,hi)

# Impossibility of separate inference of eta and contact friction from only a B scan
# in this B-independent-coefficient linear model: all field samples are scalar multiples
# of one response. This is an exact rank-one Jacobian statement, not just numerics.

# Plot three interpretable comparisons.
fig,axs=plt.subplots(1,3,figsize=(12.4,3.55))
axs[0].semilogx(deltas,friction_Z,label='fixed boundary friction')
axs[0].semilogx(deltas,slip_Z,label='fixed slip length')
axs[0].semilogx(deltas,no_slip_Z,label='no slip (limit)')
axs[0].axhline(plateau_Z,linestyle=':',label='friction plateau')
axs[0].set(xlabel=r'$\delta=\eta/(\alpha a^2)$',ylabel=r'$Z=2\pi\alpha\Delta R/B^2$',title='Distinct high-viscosity limits')
axs[0].legend(fontsize=7)
for name,beta in [('finite friction',2),('free tangential stress',0),('near no slip',2e7)]:
    Y,_,_=model(1,beta,beta)
    tt=np.linspace(1,R,270)
    axs[1].plot(tt,Y(tt),label=name)
axs[1].set(xlabel=r'$r/a$',ylabel=r'$Y=\alpha a y$',title=r'Tangential response at $\delta=1$')
axs[1].legend(fontsize=7)
axs[2].hlines([obs],xmin=0,xmax=1,color='gray',linestyle='--',label='synthetic signal')
axs[2].errorbar([0.5],[obs],yerr=[errR],fmt='o',capsize=5,label='assigned error')
axs[2].set_xlim(.1,.9)
axs[2].set_xticks([])
axs[2].set_ylabel(r'$\Delta R_B$ ($\Omega$)')
axs[2].set_title('Nuisance-bounded inversion')
text=f'Viscosity interval\n[{lo:.3e}, {hi:.3e}] kg/s\n(+2% drag/friction bounds)'
axs[2].text(.5,obs-0.007,text,va='top',ha='center',fontsize=8)
axs[2].set_ylim(obs-0.013,obs+0.004)
axs[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(DIR/'figure_slip_v4.pdf',bbox_inches='tight')
fig.savefig(DIR/'figure_slip_v4.png',dpi=175,bbox_inches='tight')
plt.close(fig)

out={'title':'Finite-friction Corbino Robin magnetoresistance, V4','synthetic':True,
     'reference':ref,'friction_Nav_are_kg_m_s':[lambda0,lambda0],
     'baseline_no_slip_deltaR_ohm':json.loads((DIR/'magneto_v3.json').read_text())['derived']['magnetoresistance_ohm'],
     'infinite_eta_plateau_ohm':plateaufixed(),
     'infinite_eta_plateau_dimensionless':plateau_Z,
     'eta_inverse_interval_kg_s':[lo,hi],
     'nuisance_ranges':{'alpha_kg_m2_s':[alpha_lo,alpha_hi],'lambda_a_and_b_kg_m_s':[lambda_lo,lambda_hi],
                        'magnetoresistance_error_ohm':errR},
     'checks':{'ODE_Bessel_crosscheck':True,'energy_identity':True,'contact_friction_ledger':True,
              'derivative_identity':True,'high_viscosity_plateau':True,
              'rank_one_B_field_scan_in_linear_model':'exact, because Delta R(B)=B^2 F(eta,alpha,lambda)'},
     'delta_grid':deltas.tolist(), 'Z_fixed_friction':friction_Z.tolist(), 'Z_fixed_slip':slip_Z.tolist()}
(DIR/'robin_v4.json').write_text(json.dumps(out,indent=2)+'\n')
print('Wrote figure_slip_v4.pdf and robin_v4.json')
