"""R4 exact algebra/rational checks and floating illustrations; not a Maxwell FDTD solver."""
import json, platform
from fractions import Fraction as F
import numpy as np, scipy, sympy as S
from scipy.linalg import expm
from scipy.optimize import root
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out={}
# Exact Drude block classification.
s,w,p,nu,a,b=S.symbols('s w p nu a b', real=True)
A=S.Matrix([[0,-w,-p],[w,0,0],[p,0,-nu]])
assert S.expand((s*S.eye(3)-A).det()-(s**3+nu*s**2+(w*w+p*p)*s+nu*w*w))==0
A0=A.subs({w:S.sqrt(3)/3,p:2*S.sqrt(6)/3,nu:3}); N=A0+S.eye(3)
assert N**3==S.zeros(3) and N**2!=S.zeros(3)
assert S.trace(N.T*N)==12 and S.trace((N**2).T*N**2)==16
assert A0+A0.T==S.diag(0,0,-6)
assert S.factor((s**3+nu*s**2+(w*w+p*p)*s+nu*w*w).subs({nu:2*a+b,w*w:a*a*b/(2*a+b),p*p:2*a*(a+b)**2/(2*a+b)}))==(a+s)**2*(b+s)
assert S.factor((s*S.eye(3)-A0).det())==(s+1)**3
assert S.simplify((s*S.eye(3)-A0).inv()[0,0]-s*(s+3)/(s+1)**3)==0
u,v,c=S.symbols('u v c')
assert S.Matrix(3,3,lambda i,j:u+v*(i+j)+c*(i+j)**2).det().expand()==-8*c**3
# Quantitative continuum sector certificate. All arithmetic below is exact.
ell_lo=F('5.813159990436');ell_hi=F('5.817580494198');L2=F('12.3453')
assert L2>2*ell_hi
R=F(171); r=F(1,2); eps=F(1,100000); delta=F(1,10**12)
assert F(96)/F(9,16)<R
assert 2+4*4+4*8 < R
lo=3-4*eps;hi=3+4*eps
# q=nu*(1/3-nu^2/27-b/3), monotone for all b in [-eps,eps].
assert F(1,3)-lo*lo/9+eps/3 < -F(1,2)
assert lo*(F(1,3)-lo*lo/27-eps/3)>eps
assert hi*(F(1,3)-hi*hi/27+eps/3)<-eps
assert eps+(hi*hi-9)/3<10*eps
# p^2>=2 => p+p0>2; use p difference <= 7 eps.
assert -eps-F(1,3)+lo*lo/3>2
B=11*eps
assert R/(1-R*B)<180
Q=F(180);M=[6*r**(k+1)*Q*Q*delta/(1-Q*delta) for k in (1,2,3)]
assert M[0]<F(97201)*delta and M[1]<F(48601)*delta and M[2]<F(24301)*delta
b_err=(M[1]+M[0])/2
c_err=(M[2]+F(3,4)*M[0]+F(3,2)*M[1]+F(3,2)*M[0])/3
assert b_err<eps and c_err<eps
# Triple defect remains nonzero even after retuning.
D=R*R*(B+delta)/(1-R*(B+delta))
assert r**3*D<F(1,2) and r*r*D<1 and r*D<2
mean_bound=4*eps/3+M[0]/3
assert mean_bound<2*eps
assert r**3*D+2*mean_bound*5+mean_bound**2*3<1
out['rational_certificate']={k:str(v) for k,v in {'gap_ratio_lower':L2/ell_hi,'resolvent_bound':R,'control_box_halfwidth':eps,'perturbation_bound':delta,'b_error':b_err,'c_error':c_err,'centered_square_error':r**3*D+2*mean_bound*5+mean_bound**2*3}.items()}
# Dimensional illustrative design.
c0=299792458.; e0=8.8541878188e-12; minor=1e-5; er=4.
f=np.sqrt([float(ell_lo),float(ell_hi)])*c0/(2*np.pi*minor*np.sqrt(er))
wp=2*np.sqrt(2)*2*np.pi*f; damp=3*np.sqrt(3)*2*np.pi*f
out['dimensional_nominal']={'natural_THz':(f/1e12).tolist(),'plasma_rad_s':wp.tolist(),'collision_s_inv':damp.tolist(),'decay_time_ps':(1e12/(np.sqrt(3)*2*np.pi*f))[::-1].tolist(),'dc_conductivity_S_m':(er*e0*wp**2/damp).tolist()}
# Independent expm and Hankel diagnostics.
An=np.array(A0,float);Nn=An+np.eye(3); ts=np.linspace(0,8,301)
err=max(np.linalg.norm(expm(An*t)-np.exp(-t)*(np.eye(3)+t*Nn+t*t*Nn@Nn/2)) for t in ts)
assert err<1e-12
h=.25; z=np.exp(-h); seq=np.exp(-h*np.arange(7))*(1+h*np.arange(7)-h*h*np.arange(7)**2)
H0=np.array([[seq[i+j] for j in range(3)] for i in range(3)]); H1=np.array([[seq[i+j+1] for j in range(3)] for i in range(3)])
assert abs(np.linalg.det(H0)-8*h**6*z**6)<1e-13
coeff=np.linalg.solve(H0,seq[3:6]); ref=np.array([z**3,-3*z*z,3*z]); assert np.max(abs(coeff-ref))<1e-10
out['local_diagnostics']={'expm_max_error':float(err),'hankel_det':float(np.linalg.det(H0)),'recurrence_max_error':float(np.max(abs(coeff-ref))),'naive_eigenvalue_split':float(np.max(abs(np.linalg.eigvals(An)+1)))}
# Fixed time optimal clipped lag drive. Example T=2, tau=1, U=1.
T=2.;tau=1.;U=1.;dmax=2*U*tau*np.log(np.cosh(T/(2*tau)))
def integ(a,b,power=1,weighted=False):
    def fun(t):
        q=np.clip(a+b*np.exp((t-T)/tau),-U,U)
        return q**power*(np.exp((t-T)/tau) if weighted else 1.)
    cuts=[0,T]
    for cap in [-U,U]:
        if b and 0<(cap-a)/b:
            t=T+tau*np.log((cap-a)/b)
            if 0<t<T:cuts.append(t)
    cuts=sorted(cuts)
    return sum(quad(fun,l,r,epsabs=1e-12)[0] for l,r in zip(cuts[:-1],cuts[1:]))
examples=[]; curves=[]
for frac in [.25,.5,.75,.9,.95,.99]:
    d=frac*dmax
    sol=root(lambda x:[integ(*x)-d,integ(*x,weighted=True)],[1.5*d/dmax,-3*d/dmax],tol=1e-10)
    residual=np.linalg.norm(sol.fun)
    assert residual<1e-9
    a_,b_=sol.x;energy=integ(a_,b_,power=2)
    uncon=d*d/(T-2*tau*np.tanh(T/(2*tau)))
    assert energy>=uncon-1e-10
    examples.append(dict(fraction=frac,angle=d,energy=energy,unbounded_energy=uncon,multipliers=sol.x.tolist(),constraint_residual=float(residual)))
    curves.append((frac,np.clip(a_+b_*np.exp((ts[:76]-T)/tau),-U,U)))
out['lag_example']={'T':T,'tau':tau,'cap':U,'dmax':dmax,'cases':examples}
# Figures with explicit diagnostic scope.
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5),constrained_layout=True)
ax[0].plot(ts,np.exp(-ts)*(1+ts-ts*ts),label='Exact electric ring-down')
ax[0].axhline(0,color='.6',lw=.7);ax[0].set(xlabel='Normalized time',ylabel='Electric amplitude');ax[0].legend(fontsize=8)
for x in [0.002,0.01,0.05]:
    eig=np.linalg.eigvals(An+np.diag([0,0,-x]));ax[1].scatter(eig.real,eig.imag,label=f'collision offset {x:g}',s=25)
ax[1].scatter([-1],[0],marker='x',color='k',label='Exact EP3');ax[1].set(xlabel='Real generator pole',ylabel='Imaginary generator pole');ax[1].legend(fontsize=7)
fig.savefig('r4_drude.pdf');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5),constrained_layout=True)
for frac,y in curves: ax[0].plot(ts[:76],y,label=f'{frac:.0%} of max angle')
ax[0].set(xlabel='Time',ylabel='Command (cap = 1)');ax[0].legend(fontsize=7)
ax[1].plot([r['fraction'] for r in examples],[r['energy'] for r in examples],'o-',label='Clipped optimum')
ax[1].plot([r['fraction'] for r in examples],[r['unbounded_energy'] for r in examples],'s--',label='Unbounded control')
ax[1].set(xlabel='Fraction of max angle',ylabel='Quadratic command cost');ax[1].legend(fontsize=8)
fig.savefig('r4_lag.pdf');plt.close(fig)
out['environment']={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':S.__version__}
Path('r4_results.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2));print('EXACT ALGEBRA AND RATIONAL ASSERTIONS PASS; floating checks are diagnostics')
