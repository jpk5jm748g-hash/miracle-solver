"""R4 local reproduction. Fraction certificates are exact; numerical checks are not formal proofs."""
import json, math, platform
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.special import ive, roots_legendre, gammaln
from scipy.linalg import expm
from scipy.optimize import brentq
from numpy.polynomial import Polynomial, Legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
res = {'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__}}
# 1. Exact analytic trajectory vs direct finite Fock propagation (conditional normalized states).
mu0=4.; alpha=math.sqrt(mu0); chi=0.7; T=math.pi/(2*chi); gam=0.13
n=np.arange(65); a=np.diag(np.sqrt(n[1:]),1); A=-1j*chi*n*n-gam*n/2
coh=lambda z: np.exp(-abs(z)**2/2 + n*np.log(complex(z))-.5*gammaln(n+1))
beta=alpha*np.exp(-gam*T/2); target=np.exp(-1j*chi*T*n*n)*coh(beta); target/=np.linalg.norm(target)
err=[]
for times in [[],[.1*T],[.2*T,.4*T,.91*T],[.01*T,.1*T,.13*T,.5*T,.8*T]]:
    state=coh(alpha); prev=0.
    for s in times:
        state=a@(np.exp(A*(s-prev))*state); prev=s
    state=np.exp(A*(T-prev))*state; state/=np.linalg.norm(state)
    state=np.exp(2j*chi*sum(times)*n)*state
    err.append(float(1-abs(np.vdot(target,state))**2))
assert max(map(abs,err))<1e-12

def cat_fidelity(mu,r,eta,L):
    l=np.arange(L+1,dtype=float); w=ive(l,2*mu)
    z=-r+1j*np.pi*l
    phi=np.exp((1-eta)*mu*np.exp(r)*(r*np.expm1(z)/z+np.expm1(-r)))
    val=float(w[0]*phi[0].real+2*np.dot(w[1:],phi[1:].real))
    v=np.arcsinh((L+1)/(2*mu))
    tail=2*np.exp(2*mu*(np.cosh(v)-1)-(L+1)*v)
    missed=(1-eta)*mu*np.expm1(r)
    return {'mu':mu,'gammaT':r,'eta':eta,'missed_mean':float(missed),'no_missed_lower':float(np.exp(-missed)),'fidelity_series_float':val,'series_tail_bound_float':float(tail),'L':L}
res['cat']={'finite_fock_infidelities':err,'small_example':cat_fidelity(16,.1,.9,120),'large_example':cat_fidelity(293**2,1e-4,.99999,6000)}
# exp(r)-1 <= r/(1-r), exp(-x)>=1-x, exact rational certificate.
mu=F(293**2); r=F(1,10000); eta=F(99999,100000)
low=1-(1-eta)*mu*r/(1-r)
assert low>F(999914,1000000)
res['cat']['large_exact_fidelity_lower']=str(low);res['cat']['large_exact_fidelity_lower_decimal']=float(low)

# 2. Nonlinear damped memory: number sectors of two-mode Kerr/Bose-Hubbard.
gamma=F(1); J=F(1); U=F(3,2); memory=[]
for k in range(1,7):
    j=np.arange(k+1); hop=np.sqrt((k-j[:-1])*(j[:-1]+1))
    H=float(J)*(np.diag(hop,1)+np.diag(hop,-1))+np.diag(float(U)/2*((k-j)*(k-j-1)+j*(j-1)))
    B=-1j*H-float(gamma)/2*np.diag(j)
    M=J*k+U*k*(k-1)/2+gamma*k/2; g=J
    tau=min(1/M,g/(4*M*M)); q=1-gamma*tau**3*g*g/192
    assert 0<q<1
    qt=float(np.linalg.norm(expm(B*float(tau)),2)**2); q1=float(np.linalg.norm(expm(B),2)**2)
    assert qt<=float(q)+2e-14 and q1<1
    memory.append({'sector':k,'M_bound':str(M),'tau':str(tau),'exact_q_upper':str(q),'one_minus_q_upper':float(1-q),'float_q_at_tau':qt,'float_q_at_1':q1})
res['nonlinear_memory']=memory

# 3. Discrete-continuum polariton enclosure (floating checks of analytic inequality).
rows=[]; c=1.; wp=1.3; w0=2.; kvec=np.array([2*np.pi,4*np.pi,6*np.pi]); q=float(np.dot(kvec,kvec)); w=w0*w0
K=lambda q:np.array([[q,-math.sqrt(q)*wp],[-math.sqrt(q)*wp,w+wp*wp]])
for N in [8,16,32,64,128,256]:
    h=1/N; qh=float(np.sum((2*c/h*np.sin(kvec*h/2))**2)); delta=h*h*np.sum(kvec**4)/12
    bound=delta+wp*delta/(math.sqrt(q)+math.sqrt(qh)); e=np.max(np.abs(np.linalg.eigvalsh(K(qh))-np.linalg.eigvalsh(K(q))))
    assert q-qh<=delta+1e-12 and e<=bound+1e-12
    rows.append({'cells_per_axis':N,'q_error':q-qh,'squared_frequency_error':float(e),'analytic_error_bound':float(bound)})
res['polariton_continuum']=rows

# 4. Free-mass Joule budget optimum: Galerkin proposal + independent rational residual certificate.
# Dimensionless T=J_budget=1, xi=1000. Objective log(S)-xi*int(d^2).
xi=1000; p=20
x,wg=roots_legendre(100); x=(x+1)/2; wg=wg/2
base=Polynomial([0,0,1,-2,1]); basis=[]; B=[]; D2=[]
for j in range(p):
    leg=Legendre.basis(j,domain=[0,1]); P=leg.convert(kind=Polynomial); basis.append(P*base)
    B.append(x*x*(1-x)**2*leg(x))
    D2.append(base.deriv(2)(x)*leg(x)+2*base.deriv()(x)*leg.deriv()(x)+base(x)*leg.deriv(2)(x))
B=np.array(B).T; D2=np.array(D2).T
mass=B.T@(wg[:,None]*B); stiff=D2.T@(wg[:,None]*D2); source=B.T@wg

def proposal(lam):
    v=np.linalg.solve(2*xi*mass+lam*stiff,source); S=source@v
    d=v/np.sqrt(S); return d,float(d@stiff@d)
lam=brentq(lambda l:proposal(l)[1]-1,1e-5,10,xtol=1e-15)
coef,cost=proposal(lam)
# exact shifted Legendre basis polynomials with ascending coefficients.
def add(a,b):
    return [(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0)) for i in range(max(len(a),len(b)))]
def scale(a,b):return [v*b for v in a]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):c[i+j]+=u*v
    return c
def diff(a,n=1):
    for _ in range(n):a=[i*a[i] for i in range(1,len(a))] or [F(0)]
    return a
def integral(a):return sum((v/F(i+1) for i,v in enumerate(a)),F(0))
def norm2(a):return integral(mul(a,a))
legs=[[F(1)],[F(-1),F(2)]]
for j in range(1,p-1):
    legs.append(scale(add(scale(mul([F(-1),F(2)],legs[j]),2*j+1),scale(legs[j-1],-j)),F(1,j+1)))
# exact rescale just below cost 1 (with rational comparison).
cc=[F(str(round(v,16))) if j%2==0 else F(0) for j,v in enumerate(coef)]
poly=[F(0)]
for z,L in zip(cc,legs):poly=add(poly,scale(mul([F(0),F(0),F(1),F(-2),F(1)],L),z))
qcost=norm2(diff(poly,2)); factor=F(999999999,1000000000)
while qcost*factor*factor>1:factor-=F(1,1000000000)
poly=scale(poly,factor); qcost=norm2(diff(poly,2)); S=integral(poly); Q=norm2(poly)
lr=F(str(lam)); residual=add(add([1/S],scale(poly,-2*xi)),scale(diff(poly,4),-lr)); r2=norm2(residual)
# ||r||<= rational upward sqrt; T=1, ||d|| <= sqrt(J/12) < 1/3; ||d-dc|| <=2/3.
def upper_sqrt(x,den=10**14):
    z=math.isqrt(x.numerator*den*den//x.denominator)
    y=F(z+1,den);assert y*y>=x;return y
rup=upper_sqrt(r2); gap=lr*(1-qcost)/2+F(2,3)*rup
ratio=1-2*gap
assert qcost<=1 and S>0 and ratio>F(999,1000), (float(ratio),float(rup),float(lam))
# no-noise quartic exact norm and area
phi=[F(0),F(0),F(1,24),F(-1,12),F(1,24)]
assert integral(phi)==norm2(diff(phi,2))==F(1,720)
res['joule_optimum']={'xi':xi,'T':1,'budget':1,'lambda_float_proposal':lam,'cost_exact_as_float':float(qcost),'S':float(S),'Q':float(Q),'normalized_qfi':float(S*S)*math.exp(-2*xi*float(Q)),'rational_residual_norm_upper':str(rup),'log_gap_upper':float(gap),'exact_ratio_lower':str(ratio),'ratio_lower_decimal':float(ratio),'candidate_polynomial_coefficients':[str(v) for v in poly],'lambda_rational':str(lr),'exact_cost':str(qcost),'exact_residual_norm_squared':str(r2)}

# 5. Plot checked synthetic examples; not laboratory data.
fig,ax=plt.subplots(figsize=(6.0,3.2))
z=np.linspace(0,1,500)
polyf=Polynomial([float(v) for v in poly]); ax.plot(z,polyf(z),label='Certified Joule-budget candidate')
ax.plot(z,np.sqrt(720)*z*z*(1-z)**2/24,'--',label='Zero-noise optimal path')
ax.set(xlabel='Normalized time',ylabel='Signed separation'); ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'r4_joule_paths.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.0,3.2))
eta_vals=np.linspace(.9,1,150); rr=0.1; mm=16
ax.plot(eta_vals,[cat_fidelity(mm,rr,v,120)['fidelity_series_float'] for v in eta_vals],label='Exact series (numerical evaluation)')
ax.plot(eta_vals,np.exp(-(1-eta_vals)*mm*np.expm1(rr)),'--',label='No-missed-jump lower bound')
ax.set(xlabel='Detection efficiency',ylabel='Target-state fidelity',ylim=(.82,1.005));ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'r4_cat_feedback.pdf');plt.close(fig)
(out/'r4_results.json').write_text(json.dumps(res,indent=2)+'\n')
print('PASS: trajectory check, rational cat lower bound, sector memory, polariton, rational Joule certificate')
print('cat exact lower',float(low),'Joule ratio lower',float(ratio),'gap',float(gap),'residual upper',float(rup))
print('small cat series',res['cat']['small_example']);print('large cat series',res['cat']['large_example'])
