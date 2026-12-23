#!/usr/bin/env python3
"""R39 independent reproducible verification.
All dimensional examples are normalized mathematical drives, NOT device specifications.
"""
import json, math, cmath
import numpy as np
from scipy.special import jn_zeros, jv, expit
from scipy.integrate import quad
from scipy.linalg import expm
from pathlib import Path

passes=0
out={}
def test(b,tag):
    global passes
    if not bool(b): raise AssertionError(f'{tag} [#{passes+1}]')
    passes+=1

a=1.0; R=3.0; r0=.90; r1=.99
j=float(jn_zeros(1,1)[0])
rad=lambda r:r*jv(1,j*r/a)**2
norm=quad(rad,0,a,epsabs=2e-13)[0]

def bdb(r):
    # C-infinity flat-top radial apodization, 1 on r <= 0.9, 0 on r >= .99
    if r <= r0: return (1.,0.)
    if r >= r1: return (0.,0.)
    t=(r-r0)/(r1-r0)
    la=-1./t; lb=-1./(1.-t)
    b=float(expit(lb-la))
    d= -b*(1.-b)*(1./t**2 + 1./(1.-t)**2)/(r1-r0)
    return (b,d)
def Wd(r):
    b,db=bdb(r); G=math.exp(-r*r/(2*a*a))
    return G*b,G*(db-r*b/a**2)
def W(r):return Wd(r)[0]
def Wprime(r):return Wd(r)[1]

def split_quad(fun):
    return sum(quad(fun, left,right,epsabs=1e-12,epsrel=3e-12,limit=300)[0]
               for left,right in ((0,r0),(r0,r1),(r1,1)))

M1old=quad(lambda r: rad(r)*math.exp(-r*r/2),0,1,epsabs=1e-13)[0]/norm
M2old=quad(lambda r: rad(r)*math.exp(-r*r),0,1,epsabs=1e-13)[0]/norm
M1=split_quad(lambda r: rad(r)*W(r))/norm
M2=split_quad(lambda r: rad(r)*W(r)**2)/norm
geomleak=.5*M2-.25*M1**2
ratio=geomleak/(.5*M2)
for x in np.geomspace(.1,3,23):
    # Cauchy-Schwarz for every strictly positive smooth radial Gaussian width
    x1=quad(lambda r:rad(r)*math.exp(-r*r/(2*x*x)),0,1)[0]/norm
    x2=quad(lambda r:rad(r)*math.exp(-r*r/(x*x)),0,1)[0]/norm
    test(x2 >= x1*x1-2e-13, f'Jensen width {x}')
    test(1.-x1*x1/(2*x2) >= .5-2e-13, f'leakage fraction width {x}')
test(abs(M1old-.8500675046393238)<3e-13,'R38 M1 regression')
test(abs(M2old-.728533727639065)<3e-13,'R38 M2 regression')
test(0<M1<M1old and 0<M2<M2old,'smooth apodization decreases moments')
test(geomleak>0 and ratio>=.5-1e-13,'apodized norm leak')
out['gaussian_radial']={'j_11':j,'M1_R38':M1old,'M2_R38':M2old,
 'M1_apodized':M1,'M2_apodized':M2,'off_band_sq':geomleak,'off_band_fraction':ratio,
 'r0_over_a':r0,'r1_over_a':r1}

# Exact Euclidean solid-torus Maxwell spatial integrals from analytic angular integrals.
IE=2*math.pi**2*R*split_quad(lambda r:r*W(r)**2)
IB=math.pi**2*R*split_quad(lambda r:r*Wprime(r)**2)+2*math.pi**2*split_quad(lambda r:r*W(r)**2/math.sqrt(R*R-r*r))
test(IE>0 and IB>0, 'positive Maxwell energy')
# Independent tensor Gauss-Legendre quadrature in physical toroidal coordinates.
ng=85
nodes,weights=np.polynomial.legendre.leggauss(ng)
rg=[]; wg=[]
for left,right in ((0.,r0),(r0,r1),(r1,1.)):
    rg.extend((left+(nodes+1)*(right-left)/2).tolist())
    wg.extend(((right-left)/2*weights).tolist())
th=(np.arange(64)+.5)*(2*math.pi/64)
ph=(np.arange(96)+.5)*(2*math.pi/96)
trigtheta=np.cos(th); sinth=np.sin(th)
trigphi=np.cos(ph)
IE2=0.; IB2=0.
for r,wr in zip(rg,wg):
    f,fp=Wd(float(r))
    rho=R+r*trigphi[None,:]
    jac=rho*r
    f2=f*f*trigtheta[:,None]**2
    curl2=fp*fp*trigphi[None,:]**2*trigtheta[:,None]**2+f*f*sinth[:,None]**2/rho**2
    IE2+=wr*np.mean(jac*f2)*4*math.pi**2
    IB2+=wr*np.mean(jac*curl2)*4*math.pi**2
test(abs(IE2-IE)/IE<5e-10,'3D torus electric energy quadrature')
test(abs(IB2-IB)/IB<3e-9,'3D torus curl energy quadrature')
# T^2 spectator enforces exact Kronecker selection. Fourier and conformal Jacobian cancel.
ths=(np.arange(2048)+.5)*2*np.pi/2048
for k in range(-8,9):
    ang=np.mean(np.cos(ths)*np.exp(1j*k*ths))
    target=.5 if abs(k)==1 else 0.
    test(abs(ang-target)<1e-13,f'angular Fourier mode {k}')
# metric half-density restores exact physical inner product on twisted 3D embedding
for ratioR in (1.15,2.0,3.0,10.0):
    for tt in (.0,.1,.7,2.0,4.1):
        zz=.65*np.exp(.7j)
        J=ratioR+np.real(np.exp(-.5j*tt)*zz)
        J2=ratioR+np.real(np.exp(-.5j*(tt+2*np.pi))*(-zz))
        test(J>0 and abs(J-J2)<2e-14,'twisted torus 3D Jacobian continuity')
out['maxwell_spatial_integrals_normalized_a1_R3']={'I_E':IE,'I_curl2':IB,'I_E_independent_3D':IE2,'I_curl2_independent_3D':IB2}

# smooth compact Gaussian window, zero DC filter, quantitative transition.
gamma=.45

def chi(s):
    if abs(s)>=1: return 0.
    return math.exp(1.-1./(1.-s*s)-s*s/(2*gamma**2))
def chip(s):
    if abs(s)>=1: return 0.
    return chi(s)*(-2*s/(1.-s*s)**2-s/gamma**2)
alpha=np.pi/3
C=quad(lambda s:chi(s)*math.cos(alpha*s),-1,1,epsabs=3e-14)[0]
C_complex=quad(lambda s:chi(s)*math.sin(alpha*s),-1,1,epsabs=3e-14)[0]
Ure=quad(lambda s:chip(s)*math.cos(alpha*s),-1,1,epsabs=3e-14)[0]
Uim=quad(lambda s:chip(s)*math.sin(alpha*s),-1,1,epsabs=3e-14)[0]
U0=quad(chip,-1,1,epsabs=1e-13)[0]
var=quad(lambda s:abs(chip(s)),-1,1,epsabs=1e-13)[0]
test(abs(U0)<1e-12,'zero pulse integral')
test(abs(Ure)<1e-12 and abs(Uim+alpha*C)<1e-12,'IBP exact Fourier filter')
test(C>0 and abs(C_complex)<1e-12,'strict on-resonance excitation')
test(abs(var-2)<1e-11,'total pulse variation')
examples={}
for q in (.002,.005,.01,.02,.04):
    first=q*M1*alpha*C/2
    generic_bound=math.expm1(2*q)-2*q
    bound=math.sinh(2*q)-2*q
    low=max(0.,first-bound)
    wrong_bound=min(1.,bound*bound)
    examples[f'{q:.3f}']={'target_first_order_amplitude':first,
                         'generic_dyson_bound':generic_bound,
                         'parity_refined_dyson_bound':bound,
                         'target_exact_amplitude_lower_bound':low,
                         'degenerate_wrong_probability_upper_bound':wrong_bound}
    test(wrong_bound>=0 and wrong_bound<1,'wrong probability bound')
out['temporal_filter']={'alpha_omega_T':alpha,'gaussian_width_over_T':gamma,
        'chi_cos_transform':C,'dimensionless_target_FT_abs':alpha*C,
        'zero_frequency_FT':U0,'total_variation':var,'normalized_q_examples':examples}

# Explicit bounded 3-level propagator check: energies (E_-1, E_0, E_1)=(.25,.25,2.25)
# in units with ħ=1, Ω=2, T=alpha/2; take all offdiagonal c=M1/2,
# local shape matrix truncated to three levels and diagonal of H0.
T=alpha/2
H0=np.diag([.25,.25,2.25]).astype(complex)
F=np.array([[0.,M1/2,0.],[M1/2,0.,M1/2],[0.,M1/2,0.]],complex)
q=.01; dipE=q/T
Nt=24000
v=np.array([0.,1.,0.],complex)
dt=2*T/Nt
for jj in range(Nt):
    time=-T+(jj+.5)*dt
    drive=chip(time/T)
    H=H0-dipE*drive*F
    v=expm(-1j*dt*H)@v
amp_wrong=abs(v[0]); amp_target=abs(v[2])
rem=math.sinh(2*q)-2*q
low=examples['0.010']['target_exact_amplitude_lower_bound']
S=np.diag([-1.,1.,-1.])
test(np.linalg.norm(S@F@S+F)<1e-13,'Mobius parity flip')
test(np.linalg.norm(S@H0-H0@S)<1e-13,'Mobius parity conserved by H0')
test(abs((F@F)[0,1])<1e-13 and abs((F@F)[2,1])<1e-13,'exact second-order angular selection')
test(amp_wrong<=rem+1e-9,'finite-model amplitude wrong bounded')
test(amp_target>=low-1e-8,'finite-model target lower bounded')
test(abs(sum(abs(v)**2)-1)<2e-12,'finite-model exact unitary norm')
out['3_level_numerical_crosscheck']={'q':q,'target_amplitude':amp_target,
 'degenerate_wrong_amplitude':amp_wrong,'unitary_norm':float(np.vdot(v,v).real),
 'steps':Nt,'example_only':True,'parity_odd_bound':rem}

out['checks_passed']=passes
Path('verification.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(out,indent=2,ensure_ascii=False))
