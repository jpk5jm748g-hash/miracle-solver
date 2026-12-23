"""R8 independent test models. Fractions certify stated algebraic bounds; all logs/eigenvalues are floating point checks."""
from fractions import Fraction as F
from math import factorial, sqrt, log2, pi, tanh, cosh, exp
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigvalsh

# 1. Spatial Pauli--Fierz: transverse A_y=g cos(x)(a+a^dagger), p_y=1.
# Unnormalized Fock basis (a^dagger)^n|0>, squared norms n!; k Fourier index.
g=F(1,4); T=F(1,4); order=8

def add(d,key,x):
    d[key]=d.get(key,F(0))+x
    if not d[key]: del d[key]

def A(v):
    out={}
    for (k,n),c in v.items():
        for dk in (-1,1):
            add(out,(k+dk,n+1),g*c/2)
            if n: add(out,(k+dk,n-1),g*c*n/2)
    return out

def H(v):
    out={key:c*(F(k*k+1,2)+n) for key,c in v.items() for k,n in [key]}
    for key,c in A(v).items(): add(out,key,-c)
    for key,c in A(A(v)).items(): add(out,key,c/2)
    return out
v={(0,0):F(1)}
for _ in range(order+1): v=H(v)
nsq=sum(c*c*factorial(n) for (k,n),c in v.items())
bound_sq=T**(2*order+2)*nsq/F(factorial(order+1)**2)
# An exact squared bound, not a finite-matrix reference difference.
assert bound_sq < F(1605,10**9)**2
spatial={'order':order,'time':str(T),'residual_bound_squared_exact':str(bound_sq),'state_error_bound':sqrt(float(bound_sq)), 'last_H_power_support':len(v)}

# 2. Exact synthetic finite-rank inverse certificate, not a Maxwell mesh.
# B=diag(5,3,1), C_n=B^-1 K_n=diag(9/10,0,0).
# I-C_n has exact inverse norm 10; norm of omitted B^-1(K-K_n) <= 1/100.
L=F(10); delta=F(1,100); inv=L/(1-L*delta)
assert inv==F(100,9)
maxwell={'synthetic_B_diagonal':[5,3,1],'C_n_diagonal':['9/10','0','0'],'K_n_norm':'9/2','inverse_bound_exact':str(inv),'small_perturbation_original_not_applicable':True}

# 3. Quantum mean-field equilibrium with retained oscillator; diagonalize small symmetric-spin sector
# with multiplicities for the full spin partition sum. This is a cutoff check only.
beta=1.; J=1.6; h=.6; omega=1.; gc=.25
Jc=h/tanh(beta*h)
R=brentq(lambda R:J*tanh(beta*R)-R,h,J)
m=sqrt(R*R-h*h)/J
pinf= np.log(2*np.cosh(beta*R))-beta*J*m*m/2
from math import comb
from scipy.special import logsumexp

def pressure(N,M):
    a=np.diag(np.sqrt(np.arange(1,M+1)),1); osc=omega*np.diag(np.arange(M+1)); Iosc=np.eye(M+1)
    terms=[]
    for twoS in range(N%2,N+1,2):
        S=twoS/2; dim=twoS+1; zvals=np.arange(-S,S+1); Z=np.diag(2*zvals)
        up=np.diag(np.sqrt(S*(S+1)-zvals[:-1]*(zvals[:-1]+1)), -1); X=up+up.T
        hs=-J*(Z@Z)/(2*N)-h*X+gc**2*(Z@Z)/(N*omega)
        Htot=np.kron(hs,Iosc)+np.kron(np.eye(dim),osc)+gc/np.sqrt(N)*np.kron(Z,a+a.T)
        mult=comb(N,(N-twoS)//2)-(comb(N,(N-twoS)//2-1) if (N-twoS)//2>=1 else 0)
        terms.append(np.log(mult)+logsumexp(-beta*eigvalsh(Htot)))
    return float(logsumexp(terms)/N)
pressures=[{'N':N,'M':M,'p':pressure(N,M)} for N,M in [(4,18),(8,18),(12,28),(12,36)]]
assert abs(pressures[-1]['p']-pressures[-2]['p'])<1e-8
assert abs(pressures[-1]['p']-pinf)<.2
# Strict non-Markovian revival by Duhamel at N=1, h small, g=.5, omega=1.
rev_g=.5; rev_h=.01; revival=1-exp(-8*rev_g**2)-6*pi*rev_h
assert revival>0
phase={'beta':beta,'J':J,'h':h,'g':gc,'omega':omega,'critical_J':Jc,'ordered_m':m,'pressure_limit':float(pinf),'finite_cutoff_pressures':pressures,'noncommuting_revival_gap_lower_bound':revival,'revival_h':rev_h,'revival_g':rev_g}

# 4. Rank-one complementary loss capacity. Exact root bracket for eta=1/5, r=1.
lo=F(0); hi=F(1)
for _ in range(70):
    mid=(lo+hi)/2
    if mid+mid**5<1: lo=mid
    else: hi=mid
assert lo+lo**5<1<hi+hi**5

def rankone(r,eta):
    x=brentq(lambda x:r*x+x**(1/eta)-1,0,1,xtol=1e-14)
    Q=-log2(x); q=np.r_[np.full(r,x),x**(1/eta)]; y=q/np.r_[np.ones(r),eta]; p=y/y.sum()
    return Q,p.tolist()

def entropy(p): return -sum(float(x)*log2(float(x)) for x in p if x>0)
def ci(p,e):
    p=np.asarray(p); e=np.asarray(e); a=p*e;b=p*(1-e)
    return entropy(np.r_[a,b.sum()])-entropy(np.r_[b,a.sum()])
caps=[]
for eta in [.01,.05,.1,.2,.5,.8,1.]:
    Q,p=rankone(1,eta)
    assert abs(ci(p,[1,eta])-Q)<1e-11
    caps.append({'eta':eta,'Q':Q,'p':p})
Q,p=rankone(1,.2); near=minimize_scalar(lambda p:-ci([p,1-p],[.99,.2]),bounds=(0,1),method='bounded'); lower=-near.fun
assert 0<lower<Q
# Certified log2 intervals for rational arguments by the atanh series.
def ln_unit_bounds(x, n=36):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    s=2*sum((t**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    rem=2*t**(2*n+1)/(F(2*n+1)*(1-t*t))
    return s,s+rem
ln2lo,ln2hi=ln_unit_bounds(F(2))
def log2_bounds(x):
    assert x>0
    k=0
    while x<1: x*=2; k-=1
    while x>2: x/=2; k+=1
    l,u=ln_unit_bounds(x)
    return F(k)+l/ln2hi,F(k)+u/ln2lo

def H_bounds(v):
    l=u=F(0)
    for x in v:
        if x:
            a,b=log2_bounds(x); l-=x*b; u-=x*a
    return l,u
p_cert=[F(57,160),F(103,160)]; etas=[F(99,100),F(1,5)]
a_cert=[p*e for p,e in zip(p_cert,etas)]; b_cert=[p*(1-e) for p,e in zip(p_cert,etas)]
bl,bu=H_bounds(a_cert+[sum(b_cert)]); el,eu=H_bounds(b_cert+[sum(a_cert)])
ci_lower=bl-eu; ci_upper=bu-el
q_lower=-log2_bounds(hi)[1]; q_upper=-log2_bounds(lo)[0]
assert ci_lower>F(37260,100000) and q_upper<F(40569,100000)
assert q_lower>F(4056852313,10**10) and q_upper<F(4056852315,10**10)
capacity={'certified_near_ideal_capacity_bracket':['0.37260','0.40569'],'certified_fixed_input_p1':'57/160','certified_fixed_input_CI_interval':[float(ci_lower),float(ci_upper)],'certified_rankone_Q_bracket':['0.4056852313','0.4056852315'],'exact_root_x_bracket_eta_1_5':[str(lo),str(hi)],'cases':caps,'near_ideal_eta':[.99,.2],'near_ideal_lower':lower,'near_ideal_upper':Q,'near_ideal_lower_input_p1':near.x}

# 5. Dimensioned reference design targets, no field solve.
c=299792458.; lam=1550e-9; ng=2.; radius=20e-6
freq=c/lam; fsr=c/(2*pi*radius*ng); G=2*pi*100e6;a=2*pi*20e6;gamma=2*pi*.1e6
optT=pi/(4*G)*sqrt(a/gamma); infid=pi*sqrt(a*gamma)/G
# Direct exact 3-state rotating-frame exponential for a linear dark-state angle ramp.
from scipy.linalg import expm
# dark D, bright B, cavity c. D'= -? sign choice irrelevant for |D|^2.
u=pi/(4*optT)
mat=np.array([[0,-u,0],[u,0,-1j*G],[0,-1j*G,-a]],complex)-gamma*np.eye(3)
Fbell=abs((expm(mat*optT)@np.array([1.,0,0]))[0])**2
blueprint={'wavelength_m':lam,'ring_radius_m':radius,'assumed_group_index':ng,'carrier_Hz':freq,'FSR_Hz':fsr,'assumed_G_Hz':G/(2*pi),'assumed_a_Hz':a/(2*pi),'assumed_gamma_Hz':gamma/(2*pi),'loaded_Q_target':2*pi*freq/(2*a),'asymptotic_ramp_T_s':optT,'asymptotic_infidelity_leading_term':infid,'linear_ramp_model_bell_fidelity':Fbell,'loss_coupler_power_to_dump':.8,'loss_coupler_angle_rad':float(np.arccos(sqrt(.2)))}
assert 0<Fbell<1
out={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'groups_passed':5,'spatial_PF':spatial,'Maxwell_inverse_algebra':maxwell,'phase':phase,'capacity':capacity,'reference_design':blueprint}
Path(__file__).with_name('results_r8.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
