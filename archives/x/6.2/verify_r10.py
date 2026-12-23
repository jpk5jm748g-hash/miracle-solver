"""R10: analytic theorem checks, rational capacity brackets, floating dynamics.
Run: OPENBLAS_NUM_THREADS=1 python verify_r10.py
No external specialist solver, actual chip field solve, or measured inputs.
"""
from fractions import Fraction as F
from pathlib import Path
from math import sqrt,pi,exp
import json,platform
import numpy as np
import scipy
from scipy.linalg import expm,solve_continuous_lyapunov
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import solve_ivp,quad

# 1. Interacting two-spin material; H, D chosen as an exact finite test model.
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.]);
H=np.kron(X,X)+.5*np.kron(Z,Z)+.25*np.kron(Z,I)
Ds=[np.kron(X,I),np.kron(I,Y)]; parity=np.kron(Z,Z)
assert np.linalg.norm(parity@H-H@parity)==0 and all(np.linalg.norm(parity@d+d@parity)==0 for d in Ds)
beta=.8; E,U=np.linalg.eigh(H); p=np.exp(-beta*(E-E.min()));p/=p.sum();rho=(U*p)@U.conj().T
D=[U.conj().T@d@U for d in Ds]
pairs=[(E[b]-E[a],np.sqrt(max(0,p[a]-p[b]))*np.array([d[a,b] for d in D])) for a in range(4) for b in range(a+1,4) if E[b]-E[a]>1e-12]
def kubo(t):
    W=expm(1j*H*t); out=[]
    for d in Ds:
        dt=W@d@W.conj().T;out.append([1j*np.trace(rho@(dt@b-b@dt)) for b in Ds])
    return np.array(out)
def osc(t):return sum(1j*(np.outer(c,c.conj())*np.exp(-1j*w*t)-np.outer(c.conj(),c)*np.exp(1j*w*t)) for w,c in pairs)
resp_error=max(np.linalg.norm(kubo(t)-osc(t)) for t in np.linspace(0,3,51));assert resp_error<1e-12
z=1j*.7; chi=sum(np.outer(c,c.conj())/(w-z)+np.outer(c.conj(),c)/(w+z) for w,c in pairs)
assert np.linalg.eigvalsh((chi+chi.conj().T)/2).min()>-1e-12
ce=chi[0,0]-chi[0,1]*chi[1,0]/(1+chi[1,1]); assert ce.real>=-1e-12
# First-order response to a constant field, compare exact finite dynamics.
field=np.array([.018,-.011]); t=1.3; H1=H-sum(f*d for f,d in zip(field,Ds)); V=expm(-1j*H1*t); out=np.array([np.trace(d@V@rho@V.conj().T).real for d in Ds]);lin=np.array([quad(lambda s:(osc(s)@field)[j].real,0,t,epsabs=1e-13)[0] for j in range(2)])
A=2*t*sum(abs(field)); cubic=exp(A)*A**3/6; err=np.max(abs(out-lin));assert err<=cubic
material={'Kubo_oscillator_kernel_max_error_float':float(resp_error),'imaginary_frequency_symmetric_part_min_eigenvalue':float(np.linalg.eigvalsh((chi+chi.conj().T)/2).min()),'longitudinal_eliminated_response_real':float(ce.real),'odd_parity_cubic_response_error_float':float(err),'analytic_cubic_bound':cubic,'test_H':'XX + ZZ/2 + ZI/4; D=(XI,IY); beta=0.8'}

# 2. Uniform-in-time variance bound in the normal small-g regime. Numerical ODE is independent sanity check.
h,w,kappa,gamma,D0,g=.6,1.,.6,.8,.05,.2
lam=2*np.linalg.eigvalsh([[kappa,-abs(g)],[-abs(g),gamma-2*D0]])[0]; C=24*gamma+4*kappa
assert gamma>2*D0 and g*g<kappa*(gamma-2*D0) and lam>0

def rhs(t,s):
    x,y,mx,my,mz=s;b=g*x+2*D0*mx
    return np.array([w*y-kappa*x,-w*x-kappa*y-2*g*mx,-2*h*my-gamma*mx,2*h*mx-2*b*mz-gamma*my,2*b*my-gamma*(mz+1)])
def Vcl(s):return np.sum((s-np.array([0,0,0,0,-1]).reshape((5,)+(1,)*(np.ndim(s)-1)))**2,axis=0)
checks=[]
for initial in ([.4,.3,0,0,1],[1,-.3,.6,.3,-.1],[-2,1,-.8,0,.2]):
    times=np.linspace(0,15,151);sol=solve_ivp(rhs,[0,15],initial,t_eval=times,rtol=1e-11,atol=1e-13);v=Vcl(sol.y);bound=Vcl(np.array(initial))*np.exp(-lam*times);assert np.max(v-bound)<1e-9
    checks.append({'initial':initial,'V_at_15':float(v[-1]),'bound_at_15':float(bound[-1])})
# Test exact operator generator identity/inequality at a finite truncation on vacuum/low occupation states.
# We restrict the tested states to photon numbers below the top two levels, so cutoff boundary commutators cannot intervene.
N=2; M=6; Is=np.eye(2**N); If=np.eye(M+1); dim=Is.shape[0]*(M+1)
a=np.diag(np.sqrt(np.arange(1,M+1)),1); S=[np.kron(o,I)+np.kron(I,o) for o in (X,Y,Z)];
Hs=np.kron(h*S[2]+D0/N*(S[0]@S[0]),If)+np.kron(Is,w*(a.T@a))+g/np.sqrt(N)*np.kron(S[0],a+a.T)
phx=np.kron(Is,a+a.T)/np.sqrt(N); phy=np.kron(Is,1j*(a.T-a))/np.sqrt(N); ms=[np.kron(s,If)/N for s in S]; Vph=phx@phx+phy@phy; Vs=ms[0]@ms[0]+ms[1]@ms[1]+(ms[2]+np.eye(dim))@(ms[2]+np.eye(dim)); VV=Vph+Vs
jumps=[np.sqrt(2*kappa)*np.kron(Is,a)]
for j in range(N):
    for R in (np.array([[0,0],[1,0]]),np.diag([0.,1.])): jumps.append(np.sqrt(gamma)*np.kron(np.kron(R,I) if j==0 else np.kron(I,R),If))
Lv=1j*(Hs@VV-VV@Hs)
for J in jumps:
    B=J.conj().T@J;Lv+=J.conj().T@VV@J-(B@VV+VV@B)/2
idx=[i*(M+1)+n for i in range(2**N) for n in range(M-1)]; gap=(Lv+lam*VV-C/N*np.eye(dim))[np.ix_(idx,idx)]
assert np.linalg.eigvalsh(gap).max()<=1e-10
phase={'lambda':float(lam),'C':C,'stationary_V_bound_C_over_lambda_N':C/lam,'classical_checks':checks,'finite_low_occupation_operator_inequality_max_eigenvalue':float(np.linalg.eigvalsh(gap).max()),'N':N,'M':M}

# 3. Exact rational logarithm and tangent certificates for the degradable flagged extension.
def ln_unit(x,n=30):
    assert 1<=x<=2
    t=(x-1)/(x+1);s=2*sum((t**(2*j+1)/F(2*j+1) for j in range(n)),F(0));return s,s+2*t**(2*n+1)/(F(2*n+1)*(1-t*t))
L2,U2=ln_unit(F(2))
def lg(x):
    assert x>0;k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,u=ln_unit(x);return F(k)+l/U2,F(k)+u/L2
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def hom(a,b):
    return add(mul(lg((a+b)/a),a),mul(lg((a+b)/b),b))
def valder(p,e,f):
    a,b=p*e,(1-p)*f;S=a+b
    return hom(a,b),sub(mul(lg(S/a),e),mul(lg(S/b),f))
def decimal_up(x,n=10):return str(F(-(-x.numerator*10**n//x.denominator),10**n))
def decimal_down(x,n=10):return str(F(x.numerator*10**n//x.denominator,10**n))
def hfloat(a,b):
    s=a+b;return -a*np.log2(a/s)-b*np.log2(b/s)
def certificate(e,f,p,p_lower):
    le,lf=min(e,1-e),min(f,1-f)
    a,da=valder(p,e,f);b,db=valder(p,le,lf);v,dv=sub(a,b),sub(da,db)
    up=v[1]+max(F(0),dv[1]*(1-p),-dv[0]*p)
    l=sub(hom(p_lower*e,(1-p_lower)*f),hom(p_lower*(1-e),(1-p_lower)*(1-f)))[0]
    def objective(t):return hfloat(float(e)*t,float(f)*(1-t))-hfloat(float(le)*t,float(lf)*(1-t))
    check=minimize_scalar(lambda t:-objective(t),bounds=(1e-8,1-1e-8),method='bounded')
    assert -check.fun<=float(up)+1e-12 and l<=up
    return {'eta':[str(e),str(f)],'tangent_p':str(p),'certified_upper_rational':decimal_up(up),'upper_float':float(up),'fixed_one_letter_lower_rational':decimal_down(l),'lower_float':float(l),'floating_extension_optimizer':float(check.x),'floating_extension_max':float(-check.fun)}
cap1=certificate(F(99,100),F(1,5),F(36422469,100000000),F(57,160));cap2=certificate(F(4,5),F(1,10),F(23987595,100000000),F(14,100))
assert F(cap1['certified_upper_rational'])<F(379755,1000000) and F(cap2['certified_upper_rational'])<F(111158,1000000)
# Verify extension isometry and degrading map on all four input matrix units by block formulas.
eta=np.array([.99,.2]);ell=np.minimum(eta,1-eta);tag=1-eta-ell;A=np.diag(np.sqrt(eta));B=np.diag(np.sqrt(ell));K=np.diag(np.sqrt(ell/eta))
for i in range(2):
    for j in range(2):
        R=np.zeros((2,2),complex);R[i,j]=1;succ=A@R@A;env=B@R@B
        assert np.linalg.norm(K@succ@K-env)<1e-14
        ev=np.trace(succ)-np.trace(K@succ@K)+np.trace(env)
        assert abs(ev-np.trace(succ))<1e-14
capacity={'reference':cap1,'superadditive_test':cap2,'R9_three_use_certified_lower':'0.0469025911','proof':'rational log series and concave tangent; no global regularized exact value'}

# 4. Exact global time-dependent release law; rates here in angular-frequency units scaled by 2pi*MHz.
g,a,ga=100.,20.1,.1
r=(sqrt(ga*ga+ga*g*g/a)-ga)/g; c=2*a*r/g; xh=g/r+ga-a+g*r
A=np.array([[-ga,-g],[g,-a]]);t0=brentq(lambda t:(expm(A*t)@[1.,0.])[1]-r*(expm(A*t)@[1.,0.])[0],0,.005,xtol=1e-15)
u,v=expm(A*t0)@[1.,0.];P=xh*r*r*u*u/(ga+g*r);upper=1-c
integral=quad(lambda t:2*a*((expm(A*t)@[1.,0.])[1]-r*(expm(A*t)@[1.,0.])[0])**2,0,t0,epsabs=1e-15)[0]
assert abs(P-(upper-integral))<1e-13
xc=sqrt((a+ga)*(a+g*g/ga));Pc=g*g/(ga*(sqrt(a+ga)+sqrt(a+g*g/ga))**2);assert Pc<P<upper
Ax=np.array([[-ga,-g],[g,-(a+xh)]]);assert np.linalg.norm(Ax@[1,r]+(ga+g*r)*np.array([1,r]))<1e-12
ns=t0*1000/(2*pi);tau=8.383380087806728e-13;power=-np.expm1(-2*xh*2*pi*1e6*tau);ratio=10*np.log10(power/(-np.expm1(-2*.1*2*pi*1e6*tau)))
port={'ratio_v_u':r,'x_hold_MHz':xh,'switch_time_ns':ns,'max_probability_float':P,'universal_upper_float':upper,'constant_port_probability':Pc,'improvement_probability':P-Pc,'penalty_integral':integral,'power_cross_coupling':float(power),'dynamic_range_dB_vs_R9_storage_limit':float(ratio),'finite_time_probability_80ns':P*(-np.expm1(-2*(ga+g*r)*(80*2*pi/1000-t0)))}
results={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'material':material,'phase':phase,'capacity':capacity,'port':port,'status':'four groups PASS; rational bounds only for capacity; other computations floating checks of analytic theorems; no external solver, actual device simulation or experiment'}
Path(__file__).with_name('results_r10.json').write_text(json.dumps(results,indent=2)+'\n'); print(json.dumps(results,indent=2))
