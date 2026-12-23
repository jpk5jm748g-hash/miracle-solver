#!/usr/bin/env python3
"""Independent R34 algebra and finite-matrix checks; these do not certify bulk superconductivity."""
import json, math, hashlib, pathlib
import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq
import sympy as sp
R=pathlib.Path(__file__).resolve().parents[1]
results={'scope':'independent local numerical and algebraic validations; NOT proof of the full physical target'}

# Four-tool model: explicit Fourier eigenvalues, with both longitudinal sectors.
rng=np.random.default_rng(3402026)
maxerr=0.0
for trial in range(250):
    sigma=rng.uniform(.04,1.7);rho=rng.uniform(.05,2.8)
    lam=rng.uniform(.3,4,size=2);mu=lam*rng.uniform(.0,.98,size=2)
    phi=rng.uniform(-1.5,1.5);chi=rng.uniform(.1,8.)
    A=np.maximum(lam-mu,lam*np.exp(-sigma*sigma/2))
    distances=np.array([abs(phi-round(phi)),abs(phi-(round(phi-.5)+.5))])
    expected=chi*max(A*np.exp(-rho*rho*distances*distances/2))
    finite=[]
    for s,delta in enumerate([0.,.5]):
      ks=[lam[s]-mu[s]]+[lam[s]*math.exp(-sigma*sigma*(i*i+j*j+k*k)/2) for i in range(-2,3) for j in range(-2,3) for k in range(-2,3) if (i,j,k)!=(0,0,0)]
      ls=[math.exp(-rho*rho*(m+delta-phi)**2/2) for m in range(-6,7)]
      finite.append(max(ks)*max(ls))
    observed=chi*max(finite)
    maxerr=max(maxerr,abs(observed-expected)/(1+abs(expected)))
assert maxerr<1.e-12,maxerr
results['spectral_fourier']={'samples':250,'max_scaled_error':maxerr,'pass':True}

# Exact minimax vs independent bounded scalar optimization.
maxerr=0.0
for trial in range(1250):
    a,b=np.exp(rng.uniform(-2,2,size=2));c=np.exp(rng.uniform(-3,2))
    x0=.25+math.log(a/b)/c
    xstar=max(0,min(.5,x0))
    F=lambda x:max(a*math.exp(-c*x*x),b*math.exp(-c*(.5-x)**2))
    exact=F(xstar)
    res=minimize_scalar(F,bounds=(0,.5),method='bounded',options={'xatol':1.e-13})
    cand=min(F(0),F(.5),res.fun)
    err=abs(cand-exact)/(1+exact)
    maxerr=max(maxerr,err)
assert maxerr<1.e-8,maxerr
results['flux_minimax']={'samples':1250,'max_scaled_error':maxerr,'pass':True}

# Full temperature susceptibility evaluated directly and the claimed log loss bound.
kB=8.617333262145e-5
Ec=.025

def susceptibility(T):
 u=Ec/(2*kB*T)
 return quad(lambda x:math.tanh(x)/x if x>1e-10 else 1-x*x/3,0,u,epsabs=2e-11,epsrel=2e-11)[0]

def T_from_A(A):
 return brentq(lambda T:A*susceptibility(T)-1,1e-4,1e6,xtol=2e-9)

max_violation=0.0
for trial in range(125):
 a,b=rng.uniform(.75,3.5,size=2);rho=rng.uniform(.03,1.5);c=rho*rho/2
 xstar=max(0,min(.5,.25+math.log(a/b)/c));Amin=max(a*math.exp(-c*xstar*xstar),b*math.exp(-c*(.5-xstar)**2))
 Astar=max(a,b);Tm=T_from_A(Amin);Ts=T_from_A(Astar)
 L=math.log(Ts/Tm);bound=(Astar/Amin-1)/(Astar*math.tanh(Ec/(2*kB*Ts)))
 max_violation=max(max_violation,L-bound)
 assert L>=-1e-9 and L<=bound+1e-9,(L,bound)
results['susceptibility_logloss']={'samples':125,'max_positive_violation':max(0.,max_violation),'pass':True}

# Helmholtz Taylor coefficient and central-field electrical budget.
x=sp.symbols('x',real=True)
zf=lambda v:(1+v*v)**sp.Rational(-3,2)
field=(zf(x-sp.Rational(1,2))+zf(x+sp.Rational(1,2)))/(2*zf(sp.Rational(1,2)))
coeff2=sp.simplify(sp.diff(field,x,2).subs(x,0)/2)
coeff4=sp.simplify(sp.diff(field,x,4).subs(x,0)/sp.factorial(4))
assert coeff2==0 and coeff4==sp.Rational(-144,125),(coeff2,coeff4)
mu0=4*math.pi*1e-7;Rcoil=.04;I=.5;Ncoil=100
B=mu0*(4/5)**1.5*Ncoil*I/Rcoil
length=2*Ncoil*2*math.pi*Rcoil
resistance=length*.0535
power=I*I*resistance
assert abs(B*1000-1.123970357)<5e-9
assert abs(power-.6723)<6e-5
results['helmholtz']={'quadratic_coefficient':str(coeff2),'quartic_coefficient':str(coeff4),'center_field_mT':B*1000,'series_wire_length_m':length,'R_ohm':resistance,'power_W':power,'pass':True}

# Three-measurement Delta method, symbolic cancellation and noise multiplier.
t,I_,res,V0,alpha,beta=sp.symbols('t I R V0 alpha beta',real=True, nonzero=True)
V=lambda time,current:current*res+V0+alpha*time+beta*time*time
est=sp.simplify((V(-t,I_)-2*V(0,-I_)+V(t,I_))/(4*I_))
assert sp.simplify(est-(res+beta*t*t/(2*I_)))==0
results['delta_three_point']={'exact_estimator':str(est),'variance_factor':'6 sigma_V^2 / (16 I^2)','pass':True}

# Electron/harmonic coupled finite-matrix sanity test for R25 exponential moment/free-energy claims.
Omega=.7;betaT=3.;d=2;M=22
he=np.array([[0,-.12],[-.12,.03]],float); ga=np.diag([.11,-.08]);
bosb=np.diag(np.sqrt(np.arange(1,M)),1)
Nop=np.diag(np.arange(M));X=bosb+bosb.T
H=np.kron(he,np.eye(M))+np.kron(np.eye(d),Omega*Nop)+np.kron(ga,X)
vals,vec=sla.eigh(H)
weights=np.exp(-betaT*vals)
Z=weights.sum()
rho=(vec*weights)@vec.T/Z
q=math.exp(-betaT*Omega);z=1.2
moment=sum(rho[e*M+n,e*M+n]*z**n for e in range(d) for n in range(M))
ce=max(-he[e,e]+sum(abs(he[e,j]) for j in range(d) if j!=e) for e in range(d));htr=min(np.diag(he));ar=.11;a2=ar*ar
C=d*math.exp(betaT*(ce+htr+a2/Omega))*((1-q)/(1-q*z))*math.exp((ar/Omega)**2*(z-1)*(1-q)/(1-q*z))
assert moment<=C+1e-11,(moment,C)

m=9
inds=[e*M+n for e in range(d) for n in range(m)]
Hcut=H[np.ix_(inds,inds)]
Zm=sum(np.exp(-betaT*sla.eigvalsh(Hcut)));free=-math.log(Z)/betaT;freem=-math.log(Zm)/betaT
p_tail=sum(rho[e*M+n,e*M+n] for e in range(d) for n in range(m,M))
p_tailprev=sum(rho[e*M+n,e*M+n] for e in range(d) for n in range(m-1,M))
# Use the actual finite-state tail probabilities in the theoretical bound (eta may instead be larger).
a=ar
from scipy.special import xlogy
h2=lambda p:float(-xlogy(p,p)-xlogy(1-p,1-p))
eps=2*a*math.sqrt(m*p_tailprev*p_tail)+h2(min(p_tail,.5))/betaT
assert -1e-12<=freem-free<=eps+1e-10,(freem-free,eps)
# Verify existence of a cutoff stable bound by direct finite trace-norm computation (Pinsker).
rs=np.zeros((d*M,d*M)); w,v=sla.eigh(Hcut);gg=np.exp(-betaT*w); rcut=(v*gg)@v.T/gg.sum();rs[np.ix_(inds,inds)]=rcut
trnorm=np.sum(abs(sla.eigvalsh(rs-rho)))
assert trnorm<=math.sqrt(2*betaT*eps)+1e-9,(trnorm,eps)
results['r25_finite_matrix']={'electronic_dim':d,'boson_dim':M,'beta_inverse_eV':betaT,'moment':moment,'mgf_upper_bound':C,'m':m,'actual_free_energy_gap_eV':freem-free,'probability_error_proxy':eps,'actual_trace_distance':trnorm,'pinsker_upper_bound':math.sqrt(2*betaT*eps),'pass':True,'caveat':'Finite-matrix example only, not proof of infinite-Fock theorem'}

# R34 one-sided Gibbs-to-Kubo improvement: coefficient and strict numeric enclosures.
eps34=math.exp(-245)
sharpened=[]
for M4,cert in [(5.23e12,1.67e-47),(8.97e11,6.89e-48)]:
   old=2*math.sqrt(2*M4*eps34/3)
   new=2*math.sqrt(M4*eps34/3)
   step=(12*eps34/M4)**.25
   assert new<cert and abs(new/old-1/math.sqrt(2))<1e-15
   sharpened.append({'M4_upper':M4,'epsilon_upper':eps34,'old_transfer_upper':old,'improved_transfer_upper':new,'certified_display_upper':cert,'optimal_h':step})
results['r34_one_sided_curvature']={'two_directions':sharpened,'improvement_factor':1/math.sqrt(2),'pass':True}

report=R/'audit'/'R34_INDEPENDENT_NUMERIC.json'
report.write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(results,ensure_ascii=False,indent=2))
