#!/usr/bin/env python3
"""Independent exact rational polynomial certificates + floating diagnostic plots.
Run: python verify.py (Python 3, sympy, numpy, matplotlib).
Rates in MHz = angular rates divided by 2*pi*1e6. All matrices use this common unit.
"""
from pathlib import Path
import json, math
import sympy as s
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
R=s.Rational; I=s.I; x=s.symbols('x',real=True)
K=s.diag(1,100,R(1,10000)); O=R(5000)
G=s.Matrix([[0,0,R(3,20)],[0,0,R(3,2)],[R(3,20),R(3,2),0]])
ke,ko=R(999,1000),R(999,10); ki=K[0,0]-ke
D=K/2+I*G-I*x*s.eye(3)
D6=D.row_join(I*G).col_join((-I*G).row_join(K/2-I*G-I*(2*O+x)*s.eye(3)))

def poly_det(M):
    # Exact polynomial determinant by interpolation; degree <= dimension.
    pts=[(j,s.expand(M.subs(x,j).det(method='domain-ge'))) for j in range(M.rows+1)]
    return s.Poly(s.expand(s.interpolate(pts,x)),x)
def abs_sq(p):
    return s.Poly(s.expand(p.as_expr()*s.conjugate(p.as_expr())),x)
def row_polys(M,row=1):
    det=poly_det(M)
    # inverse row 1, column j = cofactor(j,1)/det
    cof=[(-1)**(j+row)*poly_det(M.minor_submatrix(j,row)) for j in range(M.rows)]
    return abs_sq(det),[abs_sq(p) for p in cof]
def lower(p,h):
    # Exact lower bound on [-h,h] by triangle inequality in monomial basis.
    p=s.Poly(p,x)
    return p.nth(0)-sum(abs(p.nth(k))*h**k for k in range(1,p.degree()+1))
def certify(M, full, h, reverse=False):
    row=0 if reverse else 1
    kout=ke if reverse else ko
    den,q=row_polys(M,row)
    num=ko*ke*q[1-row]
    noise=kout*(ki*q[0]+K[2,2]*q[2])/10
    if reverse:
        # unused external microwave input may also be thermal; include direct reflection
        refl=poly_det(M)-ke*poly_det(M.minor_submatrix(0,0))
        noise+=abs_sq(s.Poly(refl,x))/10
    if full:
        # optical idler vacuum, microwave and mechanical idlers <= 0.1 quanta
        noise+=kout*(R(11,10)*K[0,0]*q[3]+K[1,1]*q[4]+R(11,10)*K[2,2]*q[5])
    num,noise=s.Poly(num,x),s.Poly(noise,x)
    e0=num.nth(0)/den.nth(0); n0=noise.nth(0)/den.nth(0)
    # find certified bounds on exact frequency interval, in steps of 1e-6 (eta)
    # and 1e-6 (noise). Binary search monotone sign conditions.
    assert lower(den,h)>0
    def bisect(pred,lo,hi):
        assert pred(lo) and not pred(hi)
        while hi-lo>1:
            mid=(lo+hi)//2
            if pred(mid): lo=mid
            else: hi=mid
        return lo
    el=R(bisect(lambda z: lower(num-R(z,10**6)*den,h)>=0,0,1100000),10**6)
    # maximum bound from polynomial (not required for lower fidelity, but reported)
    eu=R(-bisect(lambda z: lower(-num-R(z,10**6)*den,h)>=0,-1100000,0),10**6)
    nu=R(-bisect(lambda z: lower(-noise-R(z,10**6)*den,h)>=0,-1000000,0),10**6)
    assert lower(num-el*den,h)>=0 and lower(eu*den-num,h)>=0 and lower(nu*den-noise,h)>=0
    return {'center_eta':float(e0),'center_noise_upper':float(n0),'band_eta_lower':float(el),'band_eta_upper':float(eu),'band_noise_upper':float(nu),'half_bandwidth_Hz':float(h*10**6), 'eta_lower_exact':str(el),'eta_upper_exact':str(eu),'noise_upper_exact':str(nu),'den_positive':True, 'center_eta_exact':str(e0),'center_noise_exact':str(n0)}

# Exact center and finite band certifications.
passive=certify(D,False,R(1,200))
full=certify(D6,True,R(1,200))
rev=certify(D6,True,R(1,200),reverse=True)
assert rev['center_eta_exact']==full['center_eta_exact']
# Full linearized oscillator stable: stiffness M=Omega*I+2G positive by norm bound.
assert O**2>4*(G[0,2]**2+G[1,2]**2)
# Exact on-resonance RWA identities and optimized mismatch relation.
Ce=4*G[0,2]**2/(K[0,0]*K[2,2]); Co=4*G[1,2]**2/(K[1,1]*K[2,2]);
eta0=ke/K[0,0]*ko/K[1,1]*4*Ce*Co/(1+Ce+Co)**2
assert passive['center_eta_exact']==str(eta0)
# Verify the two- and three-site ideal filter denominator identities symbolically.
a,g,w=s.symbols('a g w',positive=True,real=True)
z=a-I*w
assert s.expand(abs_sq(s.Poly(z*z+g*g,w)).as_expr().subs(g,a)-(4*a**4+w**4))==0
assert s.simplify(s.expand(s.Abs(z*(-I*w*z+2*g*g))**2).subs(g,a/s.sqrt(2))-(a**6+w**6))==0
# Cross-check full/pure scattering identities in floating point, all five bath ports.
W=np.array([[math.sqrt(float(ke)),math.sqrt(float(ki)),0,0,0],[0,0,math.sqrt(float(ko)),math.sqrt(float(K[1,1]-ko)),0],[0,0,0,0,math.sqrt(float(K[2,2]))]])
WW=np.block([[W,np.zeros_like(W)],[np.zeros_like(W),W]])
J=np.diag([1]*5+[-1]*5)
Gf=np.array(G,float); Kf=np.array(K,float); eye=np.eye(3)
def transfer(d):
    dp=Kf/2+1j*Gf-1j*d*eye
    df=np.block([[dp,1j*Gf],[-1j*Gf,Kf/2-1j*Gf-1j*(2*float(O)+d)*eye]])
    sp=np.eye(5)-W.T@np.linalg.solve(dp,W)
    sf=np.eye(10)-WW.T@np.linalg.solve(df,WW)
    return sp,sf
freq=np.linspace(-.35,.35,1401)
etas=[]; etaf=[]; nfull=[]; errp=0.; errf=0.
for d in freq:
    sp,sf=transfer(d)
    etas.append(abs(sp[2,0])**2); etaf.append(abs(sf[2,0])**2)
    nfull.append(.1*(abs(sf[2,1])**2+abs(sf[2,4])**2)+sum(abs(sf[2,j+5])**2*(1.1 if j in [0,1,4] else 1) for j in range(5)))
    errp=max(errp,np.max(abs(sp@sp.conj().T-np.eye(5))))
    errf=max(errf,np.max(abs(sf@J@sf.conj().T-J)))
assert errp<1e-10 and errf<1e-10
# Fidelity and capacity at the certified worst point.
def entropy(n): return (n+1)*math.log2(n+1)-n*math.log2(n) if n>0 else 0.
def metrics(c):
    t=c['band_eta_lower']; n=c['band_noise_upper']; A=1+n
    return {'energy_1_fidelity_lower':(t/A**2)/A,'energy_10_fidelity_lower':(t/A**2)**10/A,'coherent_information_lower_bits_per_mode':max(0,math.log2(t/(1-t))-entropy(n/(1-t))),'center_eta_percent':100*c['center_eta']}
from scipy.constants import h as planck, hbar, k as kB, c as light
nu_m=5e9; nu_o=light/1550e-9; nu_p=nu_o-nu_m; n_p=(1.5e6/1e5)**2
pump=planck*nu_p*n_p*2*math.pi*(nu_m**2+(100e6/2)**2)/(99.9e6)
report={'passive':passive,'full_local_markov':full,'reverse_full_local_markov':rev,'reverse_metrics':metrics(rev),'passive_metrics':metrics(passive),'full_metrics':metrics(full),'cooperativities':[int(Ce),int(Co)],'max_passive_unitarity_residual':float(errp),'max_bogoliubov_J_unitarity_residual':float(errf),'mechanical_occupancy_20mK':1/math.expm1(planck*nu_m/(kB*.02)),'mechanical_occupancy_100mK':1/math.expm1(planck*nu_m/(kB*.1)),'pump_photons':n_p,'pump_incident_W':pump,'mechanical_Q':nu_m/100,'microwave_Q_loaded':nu_m/1e6,'optical_Q_loaded':nu_o/100e6,'scope':'Exact rational certificates for stated finite-dimensional models; floating diagnostics and design targets are not measurements.'}
(P/'results.json').write_text(json.dumps(report,indent=2)+'\n')
fig,ax=plt.subplots(figsize=(7,3.7),layout='constrained'); ax.plot(freq*1000,etas,label='Passive RWA'); ax.plot(freq*1000,etaf,'--',label='Full local-Markov model'); ax.axvspan(-5,5,alpha=.14,label='Certified band'); ax.set(xlabel='Signal detuning (kHz)',ylabel='Photon-number transfer',ylim=(0,1.03)); ax.legend(); ax.grid(alpha=.25); fig.savefig(P/'response.pdf'); plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.7),layout='constrained'); ax.semilogy(freq*1000,nfull,label='Upper bound (thermal inputs <= 0.1)'); ax.axvspan(-5,5,alpha=.14,label='Certified band'); ax.set(xlabel='Signal detuning (kHz)',ylabel='Output noise photons / mode'); ax.legend(); ax.grid(alpha=.25); fig.savefig(P/'noise.pdf'); plt.close(fig)
print(json.dumps(report,indent=2))
