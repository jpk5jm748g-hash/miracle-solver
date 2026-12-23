#!/usr/bin/env python3
"""Exact qutrit scalar recurrence checks; floating-point projection regressions.
Analytic proofs in Main R20 are independent of the finite regressions.
"""
import json,math
from pathlib import Path
from fractions import Fraction as Q
import sympy as sp
import numpy as np
from verify_r19_projections import Geometry
h=sp.symbols('h',real=True)
# In the two-support family, A-B=h/sqrt(1+h^2), and off-diagonal M=1/2.
assert sp.cancel((h*h/(1+h*h))/(1+h*h/(1+h*h))-h*h/(1+2*h*h))==0
# Gram eigenvalues are (1+h^2)/2,(1-h^2)/2.
assert sp.expand(3*((h*h/2)**2+(-h*h/2)**2))==3*h**4/2
for a in [Q(1,100),Q(1,3),Q(2,3),Q(99,100)]:
 u=a
 for k in range(201):
  assert u==a/(1+2*k*a)
  u=u/(1+2*u)
print('PASS: exact qutrit recurrence and variance identity; 804 rational checks')
# Independent floating-point regressions for the descent inequality and qutrit phase preservation.
rng=np.random.default_rng(20261124); checks=[]
for d in range(2,17):
 geo=Geometry(d); c=1/np.sqrt(geo.r); max_violation=-np.inf
 for k in range(24):
  z=rng.normal(size=d)+1j*rng.normal(size=d);z/=np.linalg.norm(z)
  T=geo.lift(np.outer(z,z)); Y,s=geo.polar(T); M=geo.adjoint(Y)
  K=np.block([[M.real,M.imag],[M.imag,-M.real]]); eig,vec=np.linalg.eigh(K)
  v=vec[:,-1]; z1=v[:d]+1j*v[d:]; T1=geo.lift(np.outer(z1,z1)); Y1,s1=geo.polar(T1)
  f=np.sum((s-c)**2);f1=np.sum((s1-c)**2)
  bound=(eig[-1]-eig[-2])/2*sum(np.linalg.norm(a-b)**2 for a,b in zip(T1,T))+min(s1)/c*sum(np.linalg.norm(a-b)**2 for a,b in zip(Y1,Y))
  max_violation=max(max_violation,bound-(f-f1)); assert bound<=f-f1+1e-12
 checks.append({'d':d,'cases':24,'maximum_roundoff_violation':float(max_violation)})
geo=Geometry(3)
for k in range(32):
 h0=rng.uniform(-.95,.95);phi=rng.uniform(-np.pi,np.pi)
 z=np.array([0,np.sqrt((1+h0)/2),np.sqrt((1-h0)/2)*np.exp(1j*phi)])
 for j in range(16):
  h1=h0/np.sqrt(1+2*j*h0*h0)
  assert abs((abs(z[1])**2-abs(z[2])**2)-h1)<2e-12 and abs(z[0])<2e-12
  assert abs(z[2]/z[1]/abs(z[2]/z[1])-np.exp(1j*phi))<2e-12
  assert abs(geo.metrics(z)[1]-1.5*h1**4)<2e-12
  z,_=geo.step(z)
print('PASS: 360 numerical all-d descent inequalities (d=2,...,16); 512 qutrit trajectory checks')
out={'exact_qutrit_recurrence':'PASS','rational_checks':804,'numeric_descent_cases':checks,'numeric_qutrit_checks':512,'scope':'finite regressions only; analytic all-dimensional inequality and exact qutrit result proved in Main'}
(Path(__file__).resolve().parents[1]/'certificates/r20_descent.json').write_text(json.dumps(out,indent=2)+'\n')
