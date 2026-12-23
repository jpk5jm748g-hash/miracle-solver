"""R3 local reproduction: exact rational force certificates and independent float checks.
No external solver, measured data, or remote job. scipy SLSQP only proposes a
feasible path; the rational primal-dual certificate does not trust its optimum.
"""
from fractions import Fraction as F
import json, platform, math, sys
import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.linalg import expm
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def integ(p,h): return sum(c*h**(j+1)/F(j+1) for j,c in enumerate(p))
def mul(p,q): return [sum(p[i]*q[k-i] for i in range(len(p)) if 0<=k-i<len(q)) for k in range(len(p)+len(q)-1)]
def polyval(p,z):
    r=F(0)
    for c in reversed(p): r=r*z+c
    return r

def path(u):
    n=len(u); h=F(1,n); d=v=F(0); ps=[]
    for a in u:
        p=[d,v,a/2]; ps.append(p); d=polyval(p,h); v+=a*h
    return ps,d,v

def moments(ps):
    h=F(1,len(ps)); return sum(integ(p,h) for p in ps),sum(integ(mul(p,p),h) for p in ps)

def exact_cert(u,xi,sub=64):
    n=len(u); h=F(1,n); ps,d,v=path(u); assert d==v==0 and max(map(abs,u))<=1
    S,Q=moments(ps); assert S>0
    gs=[[1/S-2*xi*p[0],-2*xi*p[1],-2*xi*p[2]] for p in ps]
    # k''=g with k(1)=k'(1)=0. Build k in each local cell coordinate.
    ks=[]; kval=kprime=F(0)
    for g in gs[::-1]:
        high=[F(0),F(0)]+[c/F((j+1)*(j+2)) for j,c in enumerate(g)]
        c1=kprime-polyval([j*c for j,c in enumerate(high)][1:],h)
        c0=kval-c1*h-polyval(high,h)
        p=[c0,c1]+high[2:]; ks.append(p); kval,kprime=c0,c1
    ks=ks[::-1]; lam1=-sum(integ(g,h) for g in gs)/2
    dh=h/sub; vals=[]
    for i,p in enumerate(ks):
        for j in range(sub):
            t=i*h+j*dh; vals.append(polyval(p,j*dh)-lam1*t)
    vals.append(-lam1)
    lam0=sorted(vals)[len(vals)//2]
    r=[z-lam0 for z in vals]
    integral=F(0)
    for x,y in zip(r,r[1:]):
        if x*y>=0: integral+=dh*(abs(x)+abs(y))/2
        else: integral+=dh*(x*x+y*y)/(2*(abs(x)+abs(y)))
    # |k''| <= 1/S+2 xi /16 by pointwise envelope; interpolation error <= M dh^2/8.
    M=1/S+2*xi/F(16)
    U=integral+M*dh**2/8
    gap=U-(1-2*xi*Q); assert gap>=0
    return {'S_exact':str(S),'Q_exact':str(Q),'dual_gap_exact':str(gap), 'S':float(S),'Q':float(Q),'log_objective_gap_upper':float(gap),'qfi_ratio_lower_exact':str(1-2*gap),'qfi_ratio_lower':float(1-2*gap), 'normalized_qfi':float(S)**2*math.exp(-2*float(xi*Q)), 'u_rational':[str(x) for x in u], 'cells':n,'subcells_per_cell':sub}

# Exact envelope and weak-noise threshold.
u0=[F(1),F(-1),F(-1),F(1)]
ps,d,v=path(u0); S,Q=moments(ps)
assert d==v==0 and S==F(1,32) and polyval(ps[2],F(0))==F(1,16)
weak=exact_cert(u0,F(100),32)
# Strong noise: propose rational symmetric control by finite convex program.
N=64; M=N//2; h=1/N
# Gaussian quadrature exact for quartic products within each cell.
nodes,weights=np.polynomial.legendre.leggauss(3)
t=(np.arange(N)[:,None]+(nodes+1)/2).ravel()*h
w=np.tile(weights*h/2,N); starts=np.arange(N)*h
B=.5*(np.maximum(t[:,None]-starts,0)**2-np.maximum(t[:,None]-starts-h,0)**2)
B=B[:,:M]+B[:,M:][:,::-1]; a=B.T@w; K=(B.T*w)@B
xi=F(1000)
def obj(u):
    S=a@u
    return 1e6-1e6*S if S<=0 else -math.log(S)+float(xi)*(u@K@u)
def grad(u):
    S=a@u
    return -1e6*a if S<=0 else -a/S+2*float(xi)*(K@u)
start=np.r_[np.ones(M//2),-np.ones(M//2)]*.8
sol=minimize(obj,start,jac=grad,method='SLSQP',bounds=[(-1,1)]*M,constraints=[{'type':'eq','fun':lambda u:u.sum(),'jac':lambda u:np.ones(M)}],options={'ftol':1e-13,'maxiter':2000})
r=[F(round(float(x)*10**9),10**9) for x in sol.x]; avg=sum(r)/M;r=[x-avg for x in r];scale=max(F(1),max(map(abs,r)));r=[x/scale for x in r]
strong=exact_cert(r+r[::-1],xi,64); assert F(strong['dual_gap_exact'])<F(132654,10**9) and F(strong['qfi_ratio_lower_exact'])>F(9997346,10**7)
# Unequal loss optimum, compared to exact matrix exponential and time scan.
def swap(a,b,G):
    s=(a+b)/2; delta=(a-b)/2; D=G*G-delta*delta
    if D>0:
        z=math.sqrt(D); T=math.atan2(z,s)/z
    elif D<0:
        z=math.sqrt(-D); T=math.atanh(z/s)/z
    else: T=1/s
    eta=G*G/(G*G+a*b)*math.exp(-2*s*T)
    mat=np.array([[-a,-G],[G,-b]])
    actual=expm(mat*T)[1,0]**2
    assert abs(actual-eta)<1e-12
    assert max(expm(mat*t)[1,0]**2 for t in np.linspace(0,3*T,601))<=eta+1e-12
    return dict(a=a,b=b,G=G,T=T,eta=eta,expm=actual)
swaps=[swap(.5,.5,10),swap(.5,2.,10),swap(5,.5,1),swap(.5,5,1),swap(3,1,1),swap(0,0,1)]
# Exact rational CSL shape inversion, using z=1/2 and amplitude 4 (synthetic).
z=F(1,2); amp=F(4); rates=[F(3)+F(2,3)*i+amp*(1-z**i) for i in range(4)]
u=rates[2]-2*rates[1]+rates[0];v=rates[3]-2*rates[2]+rates[1]
assert v/u==z and -u/(1-z)**2==amp
# Passive two-mode example: undamped H diag(0,1), rank-one D=vv^*/2, tau=2 pi.
# W=pi I, ||D||=1.  Gramian contraction squared <= 1 -2 pi/(1+2 pi)^2.
H=np.diag([0.,1.]); D=np.ones((2,2))/2; tau=2*math.pi
rho=1-2*math.pi/(1+tau)**2
actual=np.linalg.norm(expm((-1j*H-D)*tau),2)**2;assert actual<=rho+1e-12
# Rational broadband meter example: hbar=1, W=1, A=5, Dbar=1, Bmax=1.
W=F(1); AA=F(5); DD=F(1); bb=F(1);kk=-2*bb*DD/AA
j=bb*(W-DD*DD/AA)+AA/(4*bb);assert j==F(41,20) and kk==F(-2,5)
out={'runtime':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()},'envelope':{'S_exact':str(S),'Q_exact':str(Q),'weak_threshold':256},'weak_example':weak,'strong_example':strong,'proposal_success':bool(sol.success),'swap':swaps,'collapse_synthetic':{'rates':[str(x) for x in rates],'z':str(z),'amplitude':str(amp)},'passive_gramian':{'upper_squared_norm':rho,'actual_squared_norm':actual},'meter':{'k':str(kk),'J':str(j)},'scope':'Local exact rational certificate for force path; floating-point matrix checks; synthetic, no external run.'}
(ROOT/'r3_results.json').write_text(json.dumps(out,indent=2)+'\n')
print('envelope',S,Q,'strong certificate gap',strong['log_objective_gap_upper'],'QFI ratio lower',strong['qfi_ratio_lower']); print('swaps',swaps);print('gramian',rho,actual);print('PASS')
# Reproducible, illustrative force paths (not data).
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(6.4,3.5))
for control,label,style in [(u0,'Pointwise envelope (weak-noise optimum)','--'),(r+r[::-1],'Certified strong-noise control','-')]:
    pp,_,_=path(control); n=len(pp); tt=[]; dd=[]
    for i,p in enumerate(pp):
        for j in range(17):
            z=F(j,16*n);tt.append(float(F(i,n)+z));dd.append(float(polyval(p,z)))
    ax.plot(tt,dd,style,lw=1.8,label=label)
ax.set_xlabel('Normalized time'); ax.set_ylabel('Normalized separation');ax.grid(alpha=.25);ax.legend(fontsize=8,loc='upper right');fig.tight_layout();fig.savefig(ROOT/'force_paths.pdf');plt.close(fig)
# Independent floating-point Lorentz-mode check; analytic bounds are in the paper.
w0=2.; wp=1.; qs=[.1,1.,2.5,4.]
for q in qs:
    xs=np.roots([1,-(q+w0*w0+wp*wp),q*w0*w0]);x=min(xs);es=1+wp*wp/(w0*w0);r0=q/(es*w0*w0)
    assert 0<r0<1 and q/(es+(es-1)*r0/(1-r0))<=x<=q/es
    assert abs(x*(1+wp*wp/(w0*w0-x))-q)<1e-12
print('PASS: Lorentz mode check (floating point)')
