#!/usr/bin/env python3
"""R03 numerical checks; interval-certified matrix element is in a separate script."""
from pathlib import Path
import json, numpy as np
from scipy.linalg import null_space
from scipy.integrate import trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; O=R/'results'; FIG=R/'figures'; J={}
# Untruncated thermal TBA theorem is analytic. Numerical trapezoid Nyström checks.
beta=1.;mu=0.;c=1.;C=6.;q=1/(1+np.exp(-C));assert -mu+c*np.sqrt(beta*(C+mu))/np.pi>np.log(2)
def tba(K,dx):
    x=np.linspace(-K,K,round(2*K/dx)+1);w=x*x;weights=np.full(x.size,x[1]-x[0]);weights[[0,-1]]*=.5
    T=(c/np.pi)/(c*c+(x[:,None]-x[None,:])**2)*weights
    d=np.zeros_like(x)
    for it in range(1000):
        dn=T@np.logaddexp(0,d-w)
        if max(abs(dn-d))<1e-13: d=dn;break
        d=dn
    else: raise AssertionError('iteration')
    n=1/(1+np.exp(w-d));r=np.full_like(x,1/(2*np.pi))
    for _ in range(1000):
        rn=1/(2*np.pi)+T@(n*r)
        if max(abs(rn-r))<1e-13:r=rn;break
        r=rn
    p=trapezoid(n*r,x);e=trapezoid(x*x*n*r,x);return x,d,n,p,e,float(max(abs(d-T@np.logaddexp(0,d-w)))),it+1
rows=[]
for K,dx in [(4,.05),(6,.05),(8,.05),(8,.025),(10,.025)]:
    x,d,n,p,e,res,it=tba(K,dx);rows.append([K,dx,p,e,d.max(),res,it,np.exp(C-K*K)/(1-q)])
assert rows[-1][5]<1e-11 and abs(rows[-1][2]-rows[-2][2])<1e-10
J['tba']={'beta':beta,'c':c,'mu':mu,'C':C,'contraction_bound':q,'columns':['cutoff','dx','density','energy_density','max_correction','discrete_residual','iterations','analytic_continuum_cutoff_bound'],'rows':rows,'note':'discrete quadrature not interval certified; analytic cutoff bound excludes Nyström error'}
np.savetxt(O/'tba_r03.csv',rows,delimiter=',',header=','.join(J['tba']['columns']),comments='')
fig,ax=plt.subplots(figsize=(5.8,2.6));ax.plot(x,n,label='Bethe filling');ax.plot(x,d,label='TBA correction');ax.set(xlim=(-5,5),xlabel='Rapidity',ylabel='Dimensionless');ax.legend();fig.tight_layout();fig.savefig(FIG/'r03_tba.pdf');plt.close(fig)
# Exact rank and macro-micro identities, then smooth small-data PDE check.
M=5;v=np.arange(-M,M+1,dtype=float);Psi=np.array([v**0,v,v*v]);B=null_space(Psi);aa=[];bb=[]
for j in range(-M+2,M-1):aa.append([j-2,j+1,j+1]);bb.append([j-1,j-1,j+2])
aa.append([-2,0,0,0]);bb.append([-1,-1,-1,1]);count=lambda a:np.array([np.bincount(np.array(q)+M,minlength=len(v)) for q in a]).T;A=count(aa);Z=count(bb);S=Z-A
V=np.diag(v);g=np.exp(Psi.T@np.array([.03,.01,-.09]));D=np.diag(g);G=Psi@D@Psi.T;Jg=D@Psi.T@np.linalg.inv(G);Jmat=np.column_stack([Jg,B]);sym=Jmat.T@np.diag(1/g)@Jmat;vel=np.linalg.solve(Jmat,V@Jmat);react=-S@np.diag(np.exp(A.T@np.log(g)))@S.T@np.diag(1/g);L=B.T@react@B
checks={'block_off_diagonal':float(np.max(abs(sym[:3,3:]))),'transport_symmetry':float(np.max(abs(sym@vel-(sym@vel).T))),'source_symmetry':float(np.max(abs(sym[3:,3:]@L-(sym[3:,3:]@L).T))),'negative_source_max_eig':float(np.linalg.eigvalsh(sym[3:,3:]@L).max())}
assert max(checks[k] for k in ('block_off_diagonal','transport_symmetry','source_symmetry'))<1e-10 and checks['negative_source_max_eig']<0
J['macro_micro']=checks
Tend=.18
# independent low-amplitude refinement experiment. Well-prepared f(0)=g(u(0)).
def run(nx,epslist,dtfactor):
    x=2*np.pi*np.arange(nx)/nx;k=np.fft.fftfreq(nx,1/nx);k[nx//2]=0
    deriv=lambda y:np.fft.ifft(1j*k*np.fft.fft(y,axis=-1),axis=-1).real
    th0=np.array([.008*np.cos(x),.002*np.sin(x),-.09+0*x]);g0=np.exp(Psi.T@th0)
    def macro(th):
        g=np.exp(Psi.T@th);j=np.einsum('ai,ix,bi->xab',Psi,g,Psi);return np.linalg.solve(j,(-deriv(Psi@(v[:,None]*g))).T[...,None])[...,0].T
    def kinetic(f,e):return -v[:,None]*deriv(f)+S@(np.exp(A.T@np.log(f))-np.exp(Z.T@np.log(f)))/e
    def integrate(fun,y,dt):
        steps=int(np.ceil(Tend/dt));h=Tend/steps
        for _ in range(steps):
            a=fun(y);b=fun(y+h*a/2);c=fun(y+h*b/2);d=fun(y+h*c);y=y+h*(a+2*b+2*c+d)/6
        return y
    th=integrate(macro,th0,.0005*dtfactor);g=np.exp(Psi.T@th);rows=[];u0=np.mean(Psi@g0,axis=1)
    for e in epslist:
        f=integrate(lambda f:kinetic(f,e),g0.copy(),min(.0005,e/40)*dtfactor)
        h=np.mean(np.sum(f*np.log(f/g)-f+g,axis=0));err=np.linalg.norm(Psi@(f-g))/np.linalg.norm(Psi@g);cons=np.max(abs(np.mean(Psi@f,axis=1)-u0))
        assert f.min()>0 and cons<1e-10 and h>0
        rows.append([e,h,err,cons,float(f.min())])
    return np.array(rows)
eps=[.02,.01,.005,.0025];coarse=run(32,eps,1);fine=run(48,eps,.5)
assert np.max(abs(coarse[:,1]-fine[:,1]))<1e-9 and np.all(np.diff(fine[:,1])<0)
J['small_data_euler']={'time':Tend,'columns':['epsilon','relative_entropy','relative_macro_error','conservation_error','min_population'],'coarse':coarse.tolist(),'fine':fine.tolist(),'last_entropy_ratio':float(fine[-2,1]/fine[-1,1]),'max_entropy_refinement_difference':float(np.max(abs(coarse[:,1]-fine[:,1]))),'note':'finite velocity model, not quantum or interval certified'}
np.savetxt(O/'small_data_euler.csv',fine,delimiter=',',header=','.join(J['small_data_euler']['columns']),comments='')
fig,ax=plt.subplots(figsize=(5.8,2.8));ax.loglog(fine[:,0],fine[:,1],'o-',label='Computed relative entropy');ax.loglog(fine[:,0],fine[-1,1]*(fine[:,0]/fine[-1,0])**2,'--',label='Quadratic reference');ax.set(xlabel='Relaxation parameter',ylabel='Relative entropy at t=0.18');ax.legend();fig.tight_layout();fig.savefig(FIG/'r03_euler.pdf');plt.close(fig)
# Finite regulator nonresonance test: 3-level Hamiltonian, exact diagonalization in floating point.
H0=np.diag([0.,1.,3.]);Q=np.diag([1.,-1.,.5]);W=np.array([[0.,1.,.4],[1.,0.,.6],[.4,.6,0.]])
rows=[]
for lam in [.1,.05,.025,.0125]:
    E,U=np.linalg.eigh(H0+lam*W);Qb=U.T@Q@U;off=Qb-np.diag(np.diag(Qb));upper=2*np.linalg.norm(off,2);times=np.linspace(0,1/lam**2,2049);errs=[]
    for t in times:
        e=np.exp(1j*E*t);errs.append(np.linalg.norm(e[:,None]*Qb*e.conj()[None,:]-Qb,2))
    assert max(errs)<=upper+1e-12;rows.append([lam,float(max(errs)),float(upper)])
J['nonresonant_regulator']={'columns':['lambda','sample_max_change','uniform_bound_from_exact_eigenbasis_in_float'],'rows':rows}
(O/'verification_r03.json').write_text(json.dumps(J,indent=2)+'\n');print(json.dumps(J,indent=2));print('ALL R03 NUMERICAL ASSERTIONS PASSED')
