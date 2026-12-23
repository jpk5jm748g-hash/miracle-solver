"""R6 exact rational root enclosure, independent Jordan trace audit, FI and control checks."""
from fractions import Fraction as F
import json, io, zipfile, hashlib, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, expm_frechet, cho_factor, cho_solve
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# closed rational interval arithmetic; no float enters proof checks
class I:
    def __init__(self,x,y=None): self.lo=F(x);self.hi=F(x if y is None else y);assert self.lo<=self.hi
    @staticmethod
    def c(x): return x if isinstance(x,I) else I(x)
    def __add__(self,o): o=I.c(o);return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,o):return self+-I.c(o)
    def __rsub__(self,o):return I.c(o)+-self
    def __mul__(self,o):
        o=I.c(o);p=[a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)];return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=I.c(o);assert o.lo*o.hi>0;return self*I(1/o.hi,1/o.lo)
    def __rtruediv__(self,o):return I.c(o)/self
    def __pow__(self,n):
        if n<0:return 1/(self**(-n))
        p=I(1)
        for _ in range(n):p=p*self
        return p
    def out(self):return [str(self.lo),str(self.hi)]
    def within(self,a,b):return F(a)<=self.lo<=self.hi<=F(b)

a,b,r,m=F(1,64),F(1,8),F(20),F(1,100)
def vals(s):
    f=s+a+1/(s+b)+m*r*s/(s+r)
    fp=1-1/(s+b)**2+m*r*r/(s+r)**2
    fpp=2/(s+b)**3-2*m*r*r/(s+r)**3
    fppp=-6/(s+b)**4+6*m*r*r/(s+r)**4
    return f,fp,fpp,fppp

def R(h):
    f,fp,fpp,_=vals(-h);return f*fpp-2*fp*fp
lo=F('1.86563186336'); hi=F('1.86563186337'); assert R(lo)>0>R(hi)
hI=I(lo,hi);f,fp,fpp,fppp=vals(-hI)
D=3*fp*fpp-f*fppp # derivative with respect to h
assert D.hi<0 and fp.lo>0 and f.hi<0
cI=hI-f/fp; PI=f*f/fp;kI=a+b+r+m*r+cI-3*hI
assert cI.within('5.45023225','5.45023227') and PI.within('8.76465812','8.76465815') and kI.within('20.19396165','20.19396168')
assert (cI-hI).lo>0 and (kI-hI).lo>0
for _ in range(160):
    mid=(lo+hi)/2
    if R(mid)>0:lo=mid
    else:hi=mid
h=float((lo+hi)/2);ff,df,_,_=vals(-(lo+hi)/2);c=h-float(ff/df);P=float(ff*ff/df);k=float(a+b+r+m*r)+c-3*h
# use independently derived polynomial spectral projectors, not expm or eigenvalue fit.
A3=np.array([[-1/64,-1,-np.sqrt(35937/4096)],[1,-1/8,0],[np.sqrt(35937/4096),0,-351/64]])
A4=np.array([[-float(a+m*r),-1,-np.sqrt(P),float(r)*np.sqrt(float(m))],[1,-float(b),0,0],[np.sqrt(P),0,-c,0],[float(r)*np.sqrt(float(m)),0,0,-float(r)]])
N3=A3+15/8*np.eye(3)
Q=np.linalg.matrix_power(A4+h*np.eye(4),3)/(h-k)**3
J=np.eye(4)-Q; N=(A4+h*np.eye(4))@J
assert np.linalg.norm(N3@N3@N3)<1e-12 and np.linalg.norm(N@N@N)<1e-11 and np.linalg.norm(Q@Q-Q)<1e-12

def jordan(t,readout):
    t=np.asarray(t)*1e6
    if not readout:
        return np.exp(-15/8*t)[:,None]*(np.eye(3)[:,0]+t[:,None]*N3[:,0]+.5*t[:,None]**2*(N3@N3)[:,0])
    return np.exp(-h*t)[:,None]*(J[:,0]+t[:,None]*N[:,0]+.5*t[:,None]**2*(N@N)[:,0])+np.exp(-k*t)[:,None]*Q[:,0]
raw=Path('r6_github_raw.zip'); digest=hashlib.sha256(raw.read_bytes()).hexdigest();assert digest=='438df3846313dc3977690b3b40571afb0d5c28bfe46988223a288a5c83f7ca4d'
audit=[]
fig,axs=plt.subplots(2,1,figsize=(7,6),layout='constrained')
with zipfile.ZipFile(raw) as z:
    assert z.testzip() is None
    for row in json.loads(z.read('results.json')):
        readout=row['case']=='readout';tag=f"{row['case']}_{row['step_ns']}ns"
        d=np.loadtxt(io.BytesIO(z.read(tag+'.dat')));w=np.sqrt([1,1e4,1e4/P if readout else 1e4/(35937/4096)]+([.01] if readout else []))
        y=d[:,1:]*w;t=d[:,0];ref=jordan(t,readout);err=float(np.max(np.linalg.norm(y-ref,axis=1)))
        # exact target algebra vs decimal deck; small floating numerical discrepancies only
        assert len(t)==row['samples'] and abs(err-row['energy_norm_error'])<1e-11
        audit.append(dict(**row,independent_jordan_error=err,disagreement=abs(err-row['energy_norm_error'])))
        if row['step_ns']==1:
            axs[0].plot(t*1e6,y[:,0],label=row['case']+' SPICE',lw=1.3)
            axs[0].plot(t[::150]*1e6,ref[::150,0],'.',ms=2.5,label=row['case']+' analytic')
            axs[1].semilogy(t*1e6,np.maximum(np.linalg.norm(y-ref,axis=1),1e-15),label=row['case'])
axs[0].set(ylabel='Node voltage (V)',xlabel='Time (microseconds)');axs[0].legend(ncol=2,fontsize=8);axs[0].grid(alpha=.2)
axs[1].set(xlabel='Time (microseconds)',ylabel='Normalized state error');axs[1].legend();axs[1].grid(alpha=.2)
fig.savefig('r6_target_transients.pdf');plt.close(fig)

# Finite-bandwidth readout equilibrium variance & discrete-record FI, illustrative assumptions.
# physical parameter theta = fractional R2 perturbation; C/L fixed.
kb=1.380649e-23;temp=300.;C=1e-8;Cp=1e-10;sig=1e-6
B=A4*1e6; V=np.zeros((4,4));V[2,2]=-c*1e6
T=np.arange(81)*1e-7
z0=np.array([np.sqrt(C),0,0,0]);H=np.array([0,0,0,1/np.sqrt(Cp)])
M=np.array([expm_frechet(B*t,V*t,compute_expm=True)[0] for t in T]);Md=np.array([expm_frechet(B*t,V*t,compute_expm=False) for t in T])
mu=M@z0@H;dm=Md@z0@H
lag=np.abs(np.arange(len(T))[:,None]-np.arange(len(T))[None,:]);cov=(kb*temp*(M@H@H))[lag]+sig**2*np.eye(len(T));dcov=(kb*temp*(Md@H@H))[lag]
cho=cho_factor(cov);W=cho_solve(cho,dcov);fim=float(dm@cho_solve(cho,dm));fic=float(.5*np.trace(W@W));assert fim>0 and fic>=0
# exact free-time energy-cap solution for a>=b>0; values by floating quadrature
A,Bb,G=3.,1.,1.
def profile(lam):
    x=(2*Bb+lam*G*G)/(2*G) if lam<=2*Bb/G**2 else np.sqrt(2*Bb*lam)
    th=np.arctan(1/x)
    def fw(q):return A*np.cos(q)**2+Bb*np.sin(q)**2,(A-Bb)*np.sin(q)*np.cos(q)
    def u(q):
        f,w=fw(q)
        return G if lam==0 else min(G,(2*f/lam)/(np.sqrt(w*w+2*f/lam)+w))
    e=quad(lambda q:u(q)**2/(u(q)+fw(q)[1]),0,th,epsabs=1e-11)[0]
    ti=quad(lambda q:1/(u(q)+fw(q)[1]),0,th,epsabs=1e-11)[0]
    loss=quad(lambda q:fw(q)[0]/(u(q)+fw(q)[1]),0,th,epsabs=1e-11)[0]
    return dict(lam=float(lam),theta=float(th),energy=float(e),time=float(ti),probability=float(np.sin(th)**2*np.exp(-2*loss)))
E0=profile(0)['energy'];rows=[]
for budget in (.01,.05,.1,.2,.3,.4,.5):
    lam=0 if budget>=E0 else brentq(lambda l:profile(l)['energy']-budget,0,1e7,xtol=1e-10)
    rows.append(dict(budget=budget,**profile(lam)))
assert abs(profile(0)['probability']-1/(4*np.e**2))<1e-12
fig,ax=plt.subplots(figsize=(6.6,3.6),layout='constrained');xx=np.linspace(.001,.55,100);yy=[]
for budget in xx:
    lam=0 if budget>=E0 else brentq(lambda l:profile(l)['energy']-budget,0,1e7,xtol=1e-9)
    yy.append(100*profile(lam)['probability'])
ax.plot(xx,yy,lw=2);ax.axvline(E0,ls='--',color='.4',label='Coupling-cap optimum');ax.set(xlabel='Quadratic coupling budget (normalized)',ylabel='Optimal delivered population (%)');ax.grid(alpha=.2);ax.legend();fig.savefig('r6_control_frontier.pdf');plt.close(fig)

# passive rank-one repeated-pole cascade test; determinant lemma / transfer response.
cascade=[]
for n in range(1,9):
    At=-np.eye(n)-2*np.tril(np.ones((n,n)),-1); Cc=np.sqrt(2)*np.ones((1,n));assert np.linalg.norm(At+At.T+Cc.T@Cc)<1e-12
    Rt=np.linalg.solve(-At,Cc.T);dwell=float(np.vdot(Rt,Rt).real);assert abs(dwell-2*n)<1e-12
    cascade.append(dict(order=n,dwell=dwell,coherent_qfi_per_photon=4*dwell*dwell))
result=dict(env=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),root_interval_initial=['1.86563186336','1.86563186337'],root_derivative_interval=D.out(),rational_c_interval=cI.out(),rational_P_interval=PI.out(),rational_k_interval=kI.out(),h=h,c=c,P=P,k=k,L2_H=1e-4/P,R2_ohm=100*c/P,Cp_F=Cp,Rf_ohm=500.,artifact_sha256=digest,audit=audit,noise=dict(probe_rms_V=np.sqrt(kb*temp/Cp),node_rms_V=np.sqrt(kb*temp/C),detector_rms_V=sig,samples=len(T),fi_mean=fim,fi_covariance=fic,crb_fractional_R2=1/np.sqrt(fim+fic)),control=rows,cascade=cascade)
Path('r6_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
