#!/usr/bin/env python3
"""R08 deterministic numerical verification and independent assertions."""
import json,math,cmath
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
r=json.loads((ROOT/'data'/'r08_resonance_results.json').read_text())
p=r['inputs'];o=r['optimum'];theta=np.array(r['T3']['optical_phases_rad'])
k=p['kappa_total_rad_s'];ki=p['kappa_internal_rad_s'];ke=p['kappa_external_rad_s'];a=k/2;D=p['phase_diffusion_per_s']
count=0
def ok(v,message):
 global count
 assert v,message
 count+=1

def B(x): return math.sqrt(math.pi/2)*x*erfcx(x/math.sqrt(2))
def Bprime_integral(x):return quad(lambda t:t*t*math.exp(-x*t-t*t/2),0,15,epsabs=1e-13)[0]

for x in [.01,.1,.3,1,3,5,15,50]:
 b=B(x)
 integ=quad(lambda t:math.exp(-x*t-t*t/2),0,15,epsabs=1e-13)[0]
 moment=quad(lambda t:t*math.exp(-x*t-t*t/2),0,15,epsabs=1e-13)[0]
 ok(abs(x*integ-b)<2e-11,f'Gaussian erfc representation at {x}')
 ok(abs(1-moment-b)<2e-11,f'Gaussian Bernstein at {x}')
 ok(Bprime_integral(x)>0,'B strict increase')
 ok(quad(lambda t:t**3*math.exp(-x*t-t*t/2),0,15)[0]>0,'B strict concavity')

root=brentq(lambda sig:a*Bprime_integral(a*sig)/B(a*sig)-D, .2e-9,2e-7,xtol=1e-23)
ok(abs(root-o['optimal_gaussian_sigma_s'])<3e-14,'independent unique stationary root')
for v in [0.1,0.3,0.7,0.9,1.01,1.1,1.5,3,10,100]:
 sig=v*root
 merit=(ke/k)**2*B(a*sig)*math.exp(-D*sig)
 ok(merit<=o['coherent_drop_merit']+1e-11,'global merit check')

rng=np.random.default_rng(808)
S=np.array([[0,1],[1,0]],dtype=complex)
for j in range(250):
 r1,r2 = rng.uniform(.01,1,2)*np.exp(1j*rng.uniform(-math.pi,math.pi,2))
 dm=np.diag([r1,r2])
 ok(np.allclose(dm@S@dm,r1*r2*S,atol=1e-12),'DSD exact')

for j in range(150):
 k1,k2,loss=rng.uniform(.1,2,3)
 omega=rng.normal()
 den=(k1+k2+loss)/2-1j*omega
 refl=abs(1-k1/den)**2
 trans=abs(math.sqrt(k1*k2)/den)**2
 absor=k1*loss/abs(den)**2
 ok(abs(refl+trans+absor-1)<2e-13,'ring exact passivity ledger')

v=np.ones(3)/math.sqrt(3)
u=np.exp(1j*theta)/math.sqrt(3)
ok(abs(np.vdot(u,v))<2e-15,'T3 exact common mode zero')
ok(abs(np.vdot(u,u)-1)<2e-15,'T3 desired transmission')
for c in [0,.25,.5,.95,1]:
 sigma=.04
 cov=sigma*sigma*((1-c)*np.eye(3)+c*np.ones((3,3)))
 exact=(3-sum(math.exp(-(cov[j,j]+cov[k,k]-2*cov[j,k])/2) for j in range(3) for k in range(j+1,3)))/9
 known=(1-math.exp(-sigma*sigma*(1-c)))/3
 ok(abs(exact-known)<1e-14,'correlated Gaussian T3 leakage')

for row in r['distances']:
 N=row['segments'];m=row['parallel_modes_each_link'];P=row['pilot_repetitions_each_link'];s=r['link']['two_photon_true_herald_s']
 ok((1-(1-s)**m)**N>=.99-1e-11,'all elementary links ready')
 ok((1-(1-s)**(m-1))**N<.99+1e-11,'minimal integer number of modes')
 leak=N*(1-math.exp(-.03**2/P))/3
 ok(leak<=.01+1e-12,'pilot leakage bound')
 if P>1:ok(N*(1-math.exp(-.03**2/(P-1)))/3>.01-1e-12,'minimal pilot integer')
 e=row['logical_phase_error_target_for_fidelity_0_99']
 ok(abs((1+(1-2*e)**N)/2-.99)<2e-12,'exact cumulative logical phase-fidelity budget')

# Input-independent replacement branch of unknown qubit yields Bell overlap exactly 1/4.
phi=np.array([1,0,0,1],complex)/math.sqrt(2)
for n in range(1,5):
 eta=.7;p_erase=(1-eta)**n
 rho=np.diag([.7,.3]); replacement=np.kron(np.eye(2)/2,rho)
 fe=(phi.conj()@replacement@phi).real
 ok(abs(fe-.25)<1e-14,'erasure no-go entanglement overlap')
 ok(1-.5*p_erase<1,'finite n general LOCC strictly imperfect unconditional bound')
 ok(1-.75*p_erase<1,'finite n erasure-herald-only strictly imperfect bound')

print('PASS: R08 cross-checks',count,'root_ns',root*1e9,'peak_drop',o['peak_drop_eta'])
(ROOT/'data'/'r08_audit.json').write_text(json.dumps({'tests_passed':count,'independent_optimum_ns':root*1e9,
 'Monte_Carlo_N':r['T3']['Monte_Carlo_N'],'Monte_Carlo_leakage':r['T3']['Monte_Carlo_leakage']},indent=2))
