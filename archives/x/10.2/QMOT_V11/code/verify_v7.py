#!/usr/bin/env python3
"""V7 local numerical cross-checks of analytic model theorems; not experimental or full-wave certification."""
import json, math, platform
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar, differential_evolution
from scipy.linalg import eigh_tridiagonal
from scipy.constants import h,k,c
ROOT=Path(__file__).resolve().parents[1]

def ent(x):
    x=max(0.,x)
    return ((x+1)*math.log1p(x)-x*math.log(x))/math.log(2) if x else 0.

def cap(eta,N,E=1.):
    A=E+.5; B=eta*E+N+.5; C2=eta*E*(E+1)
    s=math.sqrt((A+B)**2-4*C2)
    l=max(0.,ent(B-.5)-ent((s+A-B)/2-.5)-ent((s-A+B)/2-.5))
    lam=eta/(1+N)
    return l,max(0.,ent(lam*E)-ent((1-lam)*E))

def eta_band(a,b,j,i,W):
    D0=(a*b+j*j)**2; D1=(a*b+j*j-W*W)**2+W*W*(a+b)**2
    return 4*(a-i)*(b-i)*j*j/max(D0,D1)

def opt(J,i,W,n,nu):
    # Rates in a consistent common unit, equal intrinsic amplitude loss.
    A=i*(1+n/nu) if n else i
    y=J*J; w=W*W
    f=lambda a:a-2*i-2*i*(y+w)/a**2-(y-w)**2/a**3
    a0=max(brentq(f,i,10*(i+J+W)),math.sqrt(max(0,y-w/2)))
    a=max(A,a0)
    cand=[(a,a,'symmetric')]
    if A>i:
        # fixed microwave width; candidate extrema of each rational branch and crossover
        b0=i+math.sqrt((A*i+y)**2/A**2)
        b1=i+math.sqrt(((A*i+y-w)**2+w*(A+i)**2)/(A*A+w))
        bs=[i,A,min(A,max(i,b0)),min(A,max(i,b1))]
        if 2*y-w-A*A>=0: bs.append(min(A,max(i,math.sqrt(2*y-w-A*A))))
        cand.extend((A,b,'asymmetric') for b in bs)
    a,b,kind=max(cand,key=lambda r:eta_band(r[0],r[1],J,i,W))
    eta=eta_band(a,b,J,i,W); v=n*i/(a-i)
    N=eta*v
    L,U=cap(eta,N)
    # Pointwise and V6 port-dependent converse, for this design's optical port.
    C=(J/i)**2; r=min(1/math.sqrt(1+C),nu/n) if n else 1/math.sqrt(1+C)
    D=1+r+(1+r)**2/(C*r)
    v6=(1-math.exp(-math.pi*2*(b-i)/W))/D
    # deterministic uniform-channel lower, pure-loss pointwise maximum upper for uniform E=1 use
    return dict(J=J,nu_budget=nu,a=a,b=b,branch=kind,eta=eta,noise=v,output_noise_at_min=N,uniform_Q_lower=L,uniform_channel_Q_upper=U,band_Q_lower_qps=2*W*1e6*L,v6_same_optical_port_upper=v6,pointwise_upper=1/D)

n=1/math.expm1(h*5e9/(k*.1)); i=.1; W=5.; J=20.
rows=[opt(J,i,W,n,nu) for nu in [5e-5,1e-4,4e-4,1e-3]]
rng=np.random.default_rng(20261202)
max_violation=0.
for _ in range(3000):
    jj=float(10**rng.uniform(-.5,2)); ii=float(10**rng.uniform(-2,0)); ww=float(10**rng.uniform(-1,1.5)); nn=float(10**rng.uniform(-2,1)); vv=float(10**rng.uniform(-5,0)); row=opt(jj,ii,ww,nn,vv)
    aa=ii*(1+nn/vv)*10**rng.uniform(0,2); bb=ii*(1+10**rng.uniform(-2,4)); j=jj*rng.uniform(.01,1)
    max_violation=max(max_violation,eta_band(aa,bb,j,ii,ww)-row['eta'])
assert max_violation<1e-11
# Independent direct optimization of 4 tabulated cases. log-coordinate bounds chosen broad.
for row in rows:
    A=i*(1+n/row['nu_budget'])
    f=lambda v:-eta_band(A+math.exp(v[0]),i+math.exp(v[1]),J,i,W)
    z=differential_evolution(f,[(-25,12),(-25,12)],seed=2026,tol=1e-10,polish=True)
    row['independent_DE_abs_gap']=abs(-z.fun-row['eta'])
    assert row['independent_DE_abs_gap']<1e-8

def pump_b(M,x,alpha):
    return np.exp(-alpha*x)*np.abs(np.sin(x*np.sqrt(np.arange(1,M+1)/M)))
def jac(b,vector=False):
    # 4F = 1 + top eig of diag(0,b_n^2)+ nearest-neighbor b_n.
    return eigh_tridiagonal(np.r_[0,b*b],b,select='i',select_range=(len(b),len(b)),eigvals_only=not vector)
def pump(M,g=.10212,loss=.1):
    alpha=loss/(g*math.sqrt(M)); tmax=math.pi/2
    # exact fixed-time optimum for all phase controls in x<=pi/2.
    f=lambda x:-(1+float(jac(pump_b(M,x,alpha))[0]))/4
    z=minimize_scalar(f,bounds=(0,tmax),method='bounded',options={'xatol':1e-13})
    x=z.x; b=pump_b(M,x,alpha); eig,V=jac(b,True); v=V[:,0]; p=v*v
    F=(1+eig[0])/4; eta=float(p[1:]@(b*b)); coherence=float(np.dot(v[:-1]*v[1:],b)); mu=float(p@np.arange(M+1))
    # analytic universal upper for any time & phase control (individual speed maxima)
    r=np.sqrt(np.arange(1,M+1)/M); xstar=np.arctan(r/alpha)/r
    bstar=np.exp(-alpha*xstar)*np.sin(r*xstar)
    ub=(1+float(jac(bstar)[0]))/4
    bM=bstar[-1]; ub_exp=(1+bM*bM+2*bM*math.cos(math.pi/(M+2)))/4
    # Explicit sine support with same mean as V6 sine state, centered M/2.
    L=min(M,max(2,int(round(M**(2/3)))))
    start=(M-L)//2+1; ns=np.arange(start,start+L); q=np.sqrt(2/(L+1))*np.sin(np.pi*np.arange(1,L+1)/(L+1)); mu2=float((q*q)@ns)
    x2=math.pi/2*math.sqrt(M/mu2); b2=pump_b(M,x2,alpha)[ns-1]
    F2=(1+float((q*q)@(b2*b2))+2*float(np.dot(q[:-1]*q[1:],b2[1:])))/4
    low2=(1+float(min(b2))**2+2*float(min(b2))*math.cos(math.pi/(L+1)))/4
    assert abs(F-(1+eta+2*coherence)/4)<1e-10 and F<=ub+1e-10 and ub<=ub_exp+1e-10
    return dict(M=M,nominal_g0_MHz=g,i_MHz=loss,x=x,T_ns=x/(2*math.pi*g*math.sqrt(M))*1000,mean=mu,eta=eta,coherence=coherence,F_lower=F,all_time_F_upper=ub,explicit_upper=ub_exp,upper_lower_gap=ub-F,centered_sine_mean=mu2,centered_sine_T_ns=x2/(2*math.pi*g*math.sqrt(M))*1000,centered_sine_F=F2,centered_sine_analytic_lower=low2,positive_qubit_capacity=coherence**2>1-eta)
pumps=[pump(M) for M in [20,100,1000,10000]]
# Qubit channel coherent information; exact positivity threshold proved analytically.
def H(p): return -sum(x*math.log2(x) for x in p if x>0)
def qubit_I(eta,kappa,p):
    d=math.sqrt((1-p-p*eta)**2+4*kappa*kappa*p*(1-p)); tr=1-p+p*eta
    return H([p*eta,1-p*eta])-H([(tr+d)/2,max(0,(tr-d)/2),p*(1-eta)])
for row in pumps:
    z=minimize_scalar(lambda p:-qubit_I(row['eta'],row['coherence'],p),bounds=(0,1),method='bounded')
    row['qubit_Q_lower']=max(0.,-z.fun)
# Representative open planar TE slab; not an annular eigenmode or real anisotropic stack.
lam=1.55e-6; a=.3e-6; nc=2.14; ns=1.44; k0=2*math.pi/lam; V=k0*a*math.sqrt(nc**2-ns**2)
u=brentq(lambda u:u*math.tan(u)-math.sqrt(V*V-u*u),1e-13,min(V,math.pi/2)*(1-1e-12)); v=math.sqrt(V*V-u*u); beta=math.sqrt((nc*k0)**2-(u/a)**2)
core=a*(1+math.sin(2*u)/(2*u)); clad=a*math.cos(u)**2/v
slab=dict(V=V,u=u,v=v,n_eff=beta/k0,field_L2_core_fraction=core/(core+clad),electric_energy_core_fraction=nc*nc*core/(nc*nc*core+ns*ns*clad),decay_length_um=a/v*1e6,dispersion_residual=u*math.tan(u)-v)
# Ideal interface law and conduction cap, same annular dimensions as V6.
A=4*math.pi*30e-6*.5e-6; d=.6e-6; T0=.02; Tstar=h*5e9/(k*math.log(11)); k0th=1.; g0=.10212e6; kp=2*math.pi*.2e6; fp=c/1.55e-6-5e9
heat=[]
for B in [1e4,1e5,1e6,math.inf]:
    P=A*(Tstar**4-T0**4)/(1/B+2*d/k0th); jj=g0*math.sqrt(P/(h*fp*kp))/1e6
    thermalrow=opt(jj,.1,5,.1,4e-4)
    heat.append(dict(interface_B=None if math.isinf(B) else B,cold_cap_nW=P*1e9,J_MHz=jj,band_eta=thermalrow['eta'],noise=thermalrow['noise']))
res=dict(version='V7',scope='analytic theorem evaluations, floating numerical corroboration only',band=rows,random_design_checks=3000,largest_sampled_violation=max_violation,pump=pumps,slab=slab,thermal_interface=heat,environment={'python':platform.python_version(),'numpy':np.__version__,'platform':platform.platform()})
(ROOT/'data/results_v7.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
