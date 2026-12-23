"""Algebraic checks and numerical residual checks; not interval validation."""
from pathlib import Path
import json, math
import sympy as s
import numpy as np
from verify import init, advance, ledger
P=Path(__file__).resolve().parent
D=json.loads((P/'results_v2.json').read_text())
# Exact averaged polynomial identities for the counterexample.
x,y,z,A,e,b=s.symbols('x y z A e b',real=True)
n=A**2*s.sin(x)**2+e**2*s.sin(y)**2
av=lambda f,var:s.integrate(s.expand_trig(f),(var,0,2*s.pi))/(2*s.pi)
assert s.simplify(av(av(n,x),y)-(A*A+e*e)/2)==0
var=av(av((n-(A*A+e*e)/2)**2,x),y)
assert s.simplify(var-(A**4+e**4)/8)==0
assert s.simplify(av(b*b*s.cos(z)**2,z)-b*b/2)==0
# Mixed positive-amplitude coefficients of N and its conjugate.
B1,B2,u1,u2,v1,v2,f=s.symbols('B1 B2 u1 u2 v1 v2 f')
X=B1*u1+B2*u2; Y=B1*v1+B2*v2
assert s.expand(f*(X**2+2*X*Y)).coeff(B1,1).coeff(B2,1)==2*f*u1*u2+2*f*u1*v2+2*f*u2*v1
assert s.expand(f*(Y**2+2*Y*X)).coeff(B1,1).coeff(B2,1)==2*f*u1*v2+2*f*u2*v1+2*f*v1*v2
# Spectral f-sum double commutator on a one-particle Fourier mode.
k,p,hbar,m=s.symbols('k p hbar m',real=True, nonzero=True)
E=lambda q:hbar**2*q*q/(2*m)
assert s.simplify(E(p+k)+E(p-k)-2*E(p)-hbar**2*k*k/m)==0
# numerical counterexample and resonance rows
assert len(D['bdg'])==9
for r in D['bdg']:
    assert abs(r['detuning'])<1e-12 and r['overlap_abs']>0
    assert max(r['eig_res_K'],r['eig_res_A'])<3e-13
    assert r['core_res']<4e-12
for r in D['nodal']:
    assert abs(r['energy_after']-4)<1e-14
    assert r['jacobian_min']>0 and abs(r['length']-8*math.pi*r['k'])<1e-12
# Direct numerical check of Fourier high-pass inequality using actual products.
p,k,K2=init(32); p=advance(p,K2,.02,.001); n=p.size
q=abs(p)**2-1; B=q*p; Apsi=np.fft.ifftn(K2*np.fft.fftn(p)); d=2*np.imag(np.conj(p)*Apsi)
ph,Q,Bh,Dh=[np.fft.fftn(f)/n for f in (p,q,B,d)]
T=2*K2*np.imag(np.conj(ph)*Bh); U=np.real(np.conj(Q)*Dh)
C=2*np.linalg.norm(K2*ph)*np.linalg.norm(K2*Bh)+np.linalg.norm(K2*Q)*np.linalg.norm(Dh)
for K in (1,2,4,8,12): assert abs(np.sum((T+U)[K2>K*K]))<=C/K**2+1e-12
for sig in (.01,.05,.1,.3): assert abs(np.sum((1-np.exp(-sig*sig*K2))*(T+U)))<=C*sig**2+1e-12
print('PASS: exact averaged counterexample identities, mixed interaction coefficient, density sum-rule commutator, 9 BdG rows, 8 counterexample rows, and 9 numerical spectral inequalities.')
print('LIMITATION: numerical inequality checks and algebraic residuals do not certify the continuum solution or the statistical limit.')
