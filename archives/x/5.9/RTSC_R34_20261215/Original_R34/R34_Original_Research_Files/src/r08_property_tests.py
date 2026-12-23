#!/usr/bin/env python3
"""Independent R08 algebraic, spectral and finite-grid regression tests.
These tests do not certify material realization nor q-continuum extrema.
"""
from pathlib import Path
import json,math
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent.parent
out=json.loads((ROOT/'results/r08_results.json').read_text())
S=.4;P=4.; lam=5.2; E=.112
nu=2*math.pi*8.617333262145e-5*300
b=math.exp(-S*S/2)
heat=lambda s:1+2*sum(math.exp(-.5*s*s*m*m) for m in range(1,150))
assert 1.022 < out['R08_explicit']['W_worst_flux'] <1.023
assert out['R08_explicit']['bare_forward_eV'] < .912
# Gaussian is pointwise nonnegative by its Poisson form, not the truncated Fourier sign.
for s in [.4,1.2,4.]:
    for q in np.linspace(-math.pi,math.pi,81):
        realq=float(q)
        summ=(math.sqrt(2*math.pi)/s)*sum(math.exp(-.5*((realq+2*math.pi*j)/s)**2) for j in range(-8,9))
        assert summ>0
        series=1+2*sum(math.exp(-.5*(s*m)**2)*math.cos(m*realq) for m in range(1,150))
        assert abs(summ-series)<2e-11

# Random positive bounded w invariant under quarter x shift, positive y/z correlated.
# Computational test of analytic weighted Rayleigh for anisotropic Gaussian.
rng=np.random.default_rng(20261011)
N=32;k=2*math.pi*np.arange(N)/N-math.pi
xx=k[:,None,None]; yy=k[None,:,None];zz=k[None,None,:]
m=np.fft.fftfreq(N)*N
G=np.exp(-.5*(S*S*m[:,None,None]**2+P*P*m[None,:,None]**2+P*P*m[None,None,:]**2))
conv=lambda v:np.fft.ifftn(np.fft.fftn(v)*G).real
u=np.broadcast_to(np.cos(xx),(N,N,N))
errors=[]
for seed in range(180):
    # trigonometric exponent gives strictly positive w, with no assumed uniformity
    a=rng.uniform(-1.,1.,size=6)
    logw=(a[0]*np.cos(4*xx)+a[1]*np.cos(8*xx)+a[2]*np.cos(yy)
          +a[3]*np.cos(zz)+a[4]*np.cos(4*xx+yy)+a[5]*np.cos(yy-zz))
    w=np.exp(logw);w/=np.mean(w)
    C=conv(w);Sw=np.mean(w*C)
    A=np.mean(w*u*conv(w*u))
    D=np.mean(w*u*u*(1+lam*C))
    Q=lam*(1+E*E/(E*E+nu*nu))*A/D
    z=out['R08_explicit']['W']
    assert Q>=z-3e-10
    assert abs(np.mean(w*u*u)-.5)<1e-11
    assert abs(np.mean(w*u*u*C)-.5*Sw)<1e-9
    assert A>=b*Sw/2-5e-10
    errors.append(Q-z)

# Numerical maximization of the bare ionic frequency on a grid of q points;
# NOT an all-continuum bound.
T=.025851999786435
B=3;hop=.8;occ=3.84
Nk=64;k=2*math.pi*np.arange(Nk)/Nk-math.pi
eps=-2*hop*(np.cos(4*k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])
mu=brentq(lambda m:expit((m-eps)/T).mean()-occ/(2*B),-5,5)
f=expit((mu-eps)/T)
deriv=f*(1-f)/T;NF=B*deriv.mean()

def c0(q):
 ep=np.roll(eps,q,axis=(0,1,2));fp=np.roll(f,q,axis=(0,1,2))
 de=ep-eps; df=f-fp; midpoint=(ep+eps)*.5
 fm=expit((mu-midpoint)/T)
 d=fm*(1-fm)/T
 r=np.divide(df,de,out=np.zeros_like(de),where=np.abs(de)>1e-8)
 r=np.where(np.abs(de)<1e-8,d,r)
 return 2*B*np.mean(r)

def hp(q):
 prod=1.
 for s,iq in zip((S,P,P),q):
    angle=2*math.pi*iq/Nk
    # positive Poisson representation avoids cancellation at q_x near pi.
    d=((angle+math.pi)%(2*math.pi))-math.pi
    theta=(math.sqrt(2*math.pi)/s)*sum(math.exp(-.5*((d+2*math.pi*j)/s)**2) for j in range(-5,6))
    prod*=theta
 return prod

qx=[0,1,2,4,6,8,12,16,20,24,28,32]
qy=[0,2,4,6,8,12,16,20,24,28,32]
rec=[]
for i in qx:
 for j in qy:
  for h in qy:
    if h>j:continue
    q=(i,j,h)
    chi=float(c0(q)); H=hp(q)
    e=E*math.sqrt(1+chi/NF*lam*H)
    rec.append((e,q,chi,H))
rec.sort(reverse=True)
np.savez_compressed(ROOT/'results/r08_qgrid_for_search.npz', qidx=np.asarray([r[1] for r in rec],int), chi=np.asarray([r[2] for r in rec]), EF=np.array([NF]), gridN=np.array([Nk]))
assert all(x[0]>E-.000001 for x in rec)
# The R08 continuum upper bound still requires a global q-controlled proof.
# Same 792 q-grid probes with tuned transverse width; they are NOT a rigorous continuum maximum.
qarr=np.asarray([r[1] for r in rec],int)
chis=np.asarray([r[2] for r in rec])
Hs=np.asarray([hp(tuple(j)) for j in qarr])

def tuned_h(q):
    prod=1.
    for sigma,iq in zip((S,2.6,2.6),q):
        ang=2*math.pi*int(iq)/Nk
        d=((ang+math.pi)%(2*math.pi))-math.pi
        prod*=(math.sqrt(2*math.pi)/sigma)*sum(math.exp(-.5*((d+2*math.pi*j)/sigma)**2) for j in range(-6,7))
    return prod
qtu=np.asarray([tuned_h(qi) for qi in qarr])
zt=E*np.sqrt(1+chis/NF*lam*qtu)
jopt=int(np.argmax(zt))
tuned_result={'tested_q_grid_points':len(zt),'sampled_max_bare_eV':float(zt[jopt]),'sampled_max_qidx':qarr[jopt].tolist(), 'sampled_max_H':float(qtu[jopt]), 'sampled_max_chi':float(chis[jopt])}
with (ROOT/'results/r08_tuned_qscan.csv').open('w') as ff:
    ff.write('qx_idx,qy_idx,qz_idx,chi0,H_tuned,bare_tuned_eV\n')
    for ii in range(len(zt)):
        ff.write(','.join(map(str,[*qarr[ii],chis[ii],qtu[ii],zt[ii]]))+'\n')
numbers_file=ROOT/'src/r08_numbers.tex'
new_command='\\newcommand{\\REightTunedSampledMax}{%.9f}'%float(zt[jopt])
existing=numbers_file.read_text()
import re as _re
existing=_re.sub(r'\\newcommand\{\\REightTunedSampledMax\}\{[^}]*\}\s*', '', existing)
numbers_file.write_text(existing.rstrip()+'\n'+new_command+'\n')
res={'tuned_transverse_2p6':tuned_result, 'positive_w_trials':len(errors),'min_weighted_Rayleigh_excess':float(min(errors)),
     'tested_q_grid_points':len(rec),'sampled_max_bare_eV':rec[0][0],
     'sampled_max_qidx':rec[0][1],
     'top_q_sample':[dict(bare_eV=float(a),qidx=q,chi=chi,H=hv) for a,q,chi,hv in rec[:20]],
     'note':'Finite q-grid scan is a lower bound for the continuum maximum, not a certified upper bound.'}
(ROOT/'results/r08_property_tests.json').write_text(json.dumps(res,indent=2))
print(json.dumps({k:v for k,v in res.items() if k!='top_q_sample'},indent=2))
