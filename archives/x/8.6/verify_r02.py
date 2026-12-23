#!/usr/bin/env python3
"""R02 numerical cross-checks. Analytic bounds are proved in manuscript; numerical values not intervals."""
import json, platform, pathlib, csv
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.optimize import brentq, minimize_scalar
from scipy.special import jv,yv
from scipy.integrate import quad
from scipy.constants import hbar,c,epsilon_0,physical_constants,elementary_charge
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mpmath as mp
P=pathlib.Path(__file__).resolve().parent

def ring(N):
    with mp.workdps(80):
        x=2*mp.pi/5
        def f(j):
            if j==0:return mp.mpf(1)
            z=2*x*mp.sin(mp.pi*j/N)
            return mp.mpf('1.5')*(mp.sin(z)/z+mp.cos(z)/z**2-mp.sin(z)/z**3)
        a=[f(j) for j in range(N)]
        ev=[mp.fsum(a[j]*mp.cos(2*mp.pi*m*j/N) for j in range(N)) for m in range(N)]
        assert min(ev)>0
        return np.array([float(v) for v in ev])

def memory(rates,p,i,t):
    N=len(rates); A=-np.diag(rates+p)+np.full((N,N),p/N)
    e=np.eye(N)[:,i]; pop=expm(A*t)@e
    tau=1/(rates[i]+p)/(1-p*np.mean(1/(rates+p)))
    independent=np.linalg.solve(-A,e).sum()
    coh=np.exp(-(rates[i]+p)*t/2)
    assert abs(tau/independent-1)<1e-10
    assert pop.min()>-1e-12 and pop.sum()<=np.exp(-min(rates)*t)+1e-12
    return pop[i],pop.sum(),coh,(1+pop[i]+2*coh)/4,tau

N=32; rr=ring(N); d=rr+1e-5; i=N//2; times=np.geomspace(1e-2,1e6,130)
mem=[]
for p in [0,1e-6,1e-4,1e-2]:
    vals=memory(d,p,i,1e4)
    mem.append(dict(dephasing=p,retrieval=vals[0],survival=vals[1],coherence=vals[2],entanglement_fidelity=vals[3],mean_population_lifetime=vals[4]))
fig,ax=plt.subplots(figsize=(6.2,3.6))
for p in [0,1e-6,1e-4,1e-2]:
    A=-np.diag(d+p)+np.full((N,N),p/N); l,V=np.linalg.eigh(A); weights=V[i,:]**2
    vals=(np.exp(np.outer(times,l))@weights)
    ax.semilogx(times,vals,label=f'dephasing = {p:g}')
ax.set(xlabel='Storage time × Gamma0',ylabel='Retrieval probability',ylim=(-.02,1.02));ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(P/'r02_memory.pdf');plt.close(fig)
# Independent density-matrix check of Fourier population dynamics and ground coherence.
N0=6; r0=ring(N0)+.02; p=.07; t=1.23
F=np.exp(2j*np.pi*np.outer(np.arange(N0),np.arange(N0))/N0)/np.sqrt(N0)
D=F@np.diag(r0)@F.conj().T; H=F@np.diag(np.arange(N0)*.13)@F.conj().T
I=np.eye(N0); A=-1j*(np.kron(I,H)-np.kron(H.T,I))-.5*(np.kron(I,D)+np.kron(D.T,I))
for j in range(N0):
    Pj=np.diag(I[j]);A+=p*(np.kron(Pj.T,Pj)-.5*(np.kron(I,Pj)+np.kron(Pj.T,I)))
v=F[:,N0//2]; rho=np.outer(v,v.conj()); R=(expm(A*t)@rho.reshape(-1,order='F')).reshape((N0,N0),order='F')
M=-np.diag(r0+p)+np.full((N0,N0),p/N0); ref=expm(M*t)@I[:,N0//2]
mem_res=np.max(np.abs(F.conj().T@R@F-np.diag(ref))); assert mem_res<1e-12
# Detuned, lossy and dephasing cavity; compare to direct Liouvillian integration.
def denom(k,g,ga,ph,delta):
    s=ga+2*ph
    return ga+k+ga*k*(k+s)/(4*g*g)+ga*k*delta*delta/(g*g*(k+s))
def dden(k,g,ga,ph,delta):
    s=ga+2*ph
    return 1+ga*(2*k+s)/(4*g*g)+ga*delta*delta*s/(g*g*(k+s)**2)
def opt(g,ga,ph,delta,ki):
    f=lambda k:denom(k,g,ga,ph,delta)-(k-ki)*dden(k,g,ga,ph,delta)
    hi=max(1.,ki+1,2*g)
    while f(hi)>0: hi*=2
    k=brentq(f,ki,hi,xtol=1e-12)
    return k,(k-ki)/denom(k,g,ga,ph,delta)
cav=[]
for g,ga,ph,delta,ki in [(10,1,0,0,0),(10,1,2,3,.5),(10,1,5,100,2),(100,1,1,0,.1),(1,1,0,100,0)]:
    k,eta=opt(g,ga,ph,delta,ki)
    H=np.array([[0,g],[g,delta]],complex);D=np.diag([ga,k]);I=np.eye(2); Pb=np.diag([1,0]);
    A=-1j*(np.kron(I,H)-np.kron(H.T,I))-.5*(np.kron(I,D)+np.kron(D.T,I))+2*ph*(np.kron(Pb.T,Pb)-.5*(np.kron(I,Pb)+np.kron(Pb.T,I)))
    rho=np.array([1,0,0,0],complex);integ=np.linalg.solve(-A,rho); check=(k-ki)*integ[3].real
    assert abs(eta-check)<1e-11 and abs(ga*integ[0].real+k*integ[3].real-1)<1e-11
    if delta==0:
        k2=ki+np.sqrt(4*g*g*denom(ki,g,ga,ph,delta)/ga);assert abs(k-k2)<1e-9
    cav.append(dict(g=g,gamma=ga,dephasing=ph,detuning=delta,intrinsic=ki,kappa_opt=k,eta=eta,liouvillian_error=abs(check-eta)))
# 3D PEC annular cavity, lengths in units of width w, inner radius 1, outer 2, h=1/2.
a,b,h=1.,2.,.5
lo=np.sqrt(np.pi**2-1/(4*a*a));hi=np.sqrt(np.pi**2-1/(4*b*b))
def secular(k):return jv(0,k*b)*yv(0,k*a)-yv(0,k*b)*jv(0,k*a)
k=brentq(secular,lo,hi,xtol=1e-14)
def radial(r):return jv(0,k*r)*yv(0,k*a)-yv(0,k*r)*jv(0,k*a)
norm=np.sqrt(2*np.pi*h*quad(lambda r:r*radial(r)**2,a,b,epsabs=1e-13)[0]); fr=abs(radial(1.5))/norm
gap2=min(1/b**2,3*np.pi**2-(1/(4*a*a)-1/(4*b*b)),(np.pi/h)**2-hi**2)
# independent high precision determinant root and normalization
with mp.workdps(60):
    kk=mp.findroot(lambda z:mp.besselj(0,2*z)*mp.bessely(0,z)-mp.bessely(0,2*z)*mp.besselj(0,z),(mp.mpf('3.1'),mp.mpf('3.15')))
    assert abs(float(kk)-k)<1e-13
    ff=lambda r:mp.besselj(0,kk*r)*mp.bessely(0,kk)-mp.bessely(0,kk*r)*mp.besselj(0,kk)
    fn=abs(ff(mp.mpf('1.5')))/mp.sqrt(mp.pi*mp.quad(lambda r:r*ff(r)**2,[1,2]));assert abs(float(fn)-fr)<1e-12
# Nonrelativistic hydrogenic 1s–2p_z matrix element (infinite nuclear mass).
a0=physical_constants['Bohr radius'][0]; Eh=physical_constants['Hartree energy'][0]; dip=elementary_charge*a0*256/(243*np.sqrt(2));omega=3*Eh/(8*hbar);lam=2*np.pi*c/omega;w=k*c/omega
vacgamma=omega**3*dip**2/(3*np.pi*epsilon_0*hbar*c**3);g1=dip*np.sqrt(omega/(2*hbar*epsilon_0))*fr/w**1.5
maxwell=dict(kw=k,analytic_lower=lo,analytic_upper=hi,dimensionless_gap_squared_lower=gap2,mode_at_midring=fr,determinant_residual=abs(secular(k)),root_60digit=mp.nstr(kk,60),hydrogenic=dict(dipole_Cm=dip,wavelength_m=lam,width_m=w,g1_rad_s=g1,g32_rad_s=np.sqrt(32)*g1,free_space_gamma_s=vacgamma,g32_over_omega=np.sqrt(32)*g1/omega))
# Exact finite Dicke-sector kernels: verify combinatorial count using incidence matrices.
from itertools import combinations
from math import comb
kernel=[]
for N in range(2,9):
    for n in range(1,N+1):
        cols=list(combinations(range(N),n)); rows=list(combinations(range(N),n-1)); idx={r:j for j,r in enumerate(rows)}; J=np.zeros((len(rows),len(cols)))
        for j,S in enumerate(cols):
            for s in S:J[idx[tuple(x for x in S if x!=s)],j]=1
        null=len(cols)-np.linalg.matrix_rank(J); expected=max(0,comb(N,n)-comb(N,n-1));assert null==expected
        kernel.append([N,n,int(null)])
# TEM rank-one spectral density and finite-regulator dressed-state example.
ratio=3/(2*(.15*np.pi)**2*np.log(2)); N=32
G=2*ratio*np.ones((N,N));ev=np.linalg.eigvalsh(G)
assert abs(ev[-1]-2*N*ratio)<1e-10 and np.max(np.abs(ev[:-1]))<1e-10
# Toy regulated sector, rates in common units; not a physical coupling estimate.
cutoff=3.;hm=1.;C=np.diag([3.,4.,6.]);v=np.array([.2,.1,.15]);assert v@v<hm*cutoff
HH=np.block([[np.array([[hm]]),v[None,:]],[v[:,None],C]])
eig,vec=np.linalg.eigh(HH);E=eig[0];Z=abs(vec[0,0])**2
Eroot=brentq(lambda x:x-hm+v@np.linalg.solve(C-x*np.eye(3),v),0,hm)
Zlo=1/(1+(v@v)/(cutoff-hm)**2)
assert abs(E-Eroot)<1e-12 and Z>=Zlo and 0<E<=hm
# Finite constant-envelope swap: under-, critical-, and over-damped cases.
pulse=[]
for Omega,ds,db in [(1.,.1,.2),(1.,0.,4.),(1.,0.,8.),(1.,0.,0.)]:
    a=(ds+db)/4;nu2=Omega**2-(ds-db)**2/16
    if a==0:tstar=np.pi/(2*Omega)
    elif nu2>0:tstar=np.arctan(np.sqrt(nu2)/a)/np.sqrt(nu2)
    elif nu2==0:tstar=1/a
    else:tstar=np.arctanh(np.sqrt(-nu2)/a)/np.sqrt(-nu2)
    if nu2>0:val=Omega**2*np.exp(-2*a*tstar)*(np.sin(np.sqrt(nu2)*tstar)/np.sqrt(nu2))**2
    elif nu2==0:val=Omega**2*np.exp(-2*a*tstar)*tstar*tstar
    else:val=Omega**2*np.exp(-2*a*tstar)*(np.sinh(np.sqrt(-nu2)*tstar)/np.sqrt(-nu2))**2
    B=-1j*np.array([[0.,Omega],[Omega,0.]])-np.diag([ds,db])/2
    val2=abs(expm(B*tstar)[1,0])**2;assert abs(val-val2)<1e-12
    pulse.append(dict(Omega=Omega,ds=ds,db=db,time_opt=tstar,probability=val,error=abs(val-val2)))
port=dict(tem_single_over_vacuum=ratio,half_line_bright_over_vacuum=2*N*ratio,kb=.2*np.pi,rank_one_residual=float(np.max(np.abs(ev[:-1]))),toy_dressed=dict(E=E,atomic_weight=Z,atomic_weight_lower=Zlo,root_error=abs(E-Eroot)))
result=dict(versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),memory=mem,independent_density_residual=float(mem_res),cavity=cav,maxwell=maxwell,kernel_test_cases=len(kernel),tem_port=port,pulse=pulse)
(P/'r02_verification.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
