"""Executable two-slice Gaussian density-HS ULA with exact analytic gradient.
A Kramers-breaking Zeeman/spin-flux configuration is used intentionally.
"""
from pathlib import Path
import importlib.util, json, numpy as np
from scipy.linalg import expm
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('soc',here/'kramers_soc_verify.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
N=4;M=2;beta=.73;U=np.array([.8,.6,.7,.5]);tau=beta/M
K=mod.make_kinetic((2,2))
for x in range(N):
    K[2*x,2*x]+=.34+.07*x;K[2*x+1,2*x+1]-=.22+.05*x
K[0,6]+=.13j;K[6,0]-=.13j
E=expm(-tau*K); lam=np.sqrt(tau*U)

def val_grad(phi):
    f=phi.reshape(2,N)
    d1=np.repeat(np.exp(lam*f[0]),2)
    d2=np.repeat(np.exp(lam*f[1]),2)
    A=E@np.diag(d2)@E
    B=A@np.diag(d1)
    Q=np.eye(2*N)+B
    ld=np.linalg.slogdet(Q)
    assert abs(ld[0].imag)<1e-10 and ld[0].real>0
    Qinv=np.linalg.inv(Q)
    c1=np.diag(Qinv@A)*d1
    c2=np.diag(E@np.diag(d1)@Qinv@E)*d2
    occ1=np.array([sum(c1[2*x:2*x+2]) for x in range(N)]).real
    occ2=np.array([sum(c2[2*x:2*x+2]) for x in range(N)]).real
    grad=(f+lam[None,:]-lam[None,:]*np.array([occ1,occ2])).reshape(-1)
    V=.5*np.dot(phi,phi)+np.dot(lam,np.sum(f,axis=0))-ld[1]
    return V,grad

rng=np.random.default_rng(20261119); x=rng.normal(size=2*N)
V,g=val_grad(x); gs=[];eta=2e-5
for j in range(len(x)):
    e=np.eye(len(x))[j]*eta
    gs.append((val_grad(x+e)[0]-val_grad(x-e)[0])/(2*eta))
gerr=float(max(abs(g-np.array(gs))))
assert gerr<2e-8, gerr
m=1-beta*max(U);d=2*N;eps_W=1.3
h=min(1.,(eps_W*m/(4*np.sqrt(d)))**2)
A=np.sqrt(beta*sum(U))/m+np.sqrt(d/m)
k=max(0,int(np.ceil(np.log(2*A/eps_W)/(m*h))))
x=np.zeros(2*N)
for _ in range(k):
    x=x-h*val_grad(x)[1]+np.sqrt(2*h)*rng.normal(size=2*N)
err=A*np.exp(-m*h*k)+np.sqrt(d)/m*(h/2+2*np.sqrt(2)/3*np.sqrt(h))
assert err<eps_W
res={'gradient_finite_difference_max_abs_error':gerr,'m':float(m),'h':float(h),
 'steps':k,'certified_W2_upper_bound':float(err),'target_W2':eps_W,
 'last_state_norm':float(np.linalg.norm(x)),'last_grad_norm':float(np.linalg.norm(val_grad(x)[1]))}
(here.parent/'results'/'soc_langevin_2slice.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
