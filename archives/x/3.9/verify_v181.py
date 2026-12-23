#!/usr/bin/env python3
"""Independent checks of V181 rank-four force and exact optimized Gram gain.

All symbolic polynomial checks are exact. Monte Carlo checks are
secondary diagnostics only and are NOT used as proofs of Drude decay.
"""
import json, math, sys
from pathlib import Path
import numpy as np
import sympy as sp
from fractions import Fraction

RESULTS={"version":"V181","symbolic_checks":0,"algebraic_numeric_checks":0,"mc_diagnostics":0,"failures":[]}

def check(test, kind, label):
    if not bool(test):
        RESULTS["failures"].append(label)
        raise AssertionError(label)
    RESULTS[kind]+=1

def wick(expr, coords, T=sp.Integer(2)):
    """Exact Gaussian monomial moment functional via Wick's theorem."""
    poly=sp.Poly(sp.expand(expr), *coords)
    total=0
    for degrees, coeff in poly.terms():
        if any(d & 1 for d in degrees):continue
        t=coeff
        for d in degrees:
            t *= sp.factorial2(d-1)*T**(d//2) if d else 1
        total+=t
    return sp.expand(total)

# Exact, symbolic Liouville quartic top-of-chaos; independent of U.
for N in (3,4,5):
    p=sp.symbols('p:'+str(N)); q=sp.symbols('q:'+str(N))
    gg=sp.symbols('g'); V=sp.symbols('V',positive=True)
    Q=-3*gg/(2*sp.sqrt(V))*sum((q[(x+1)%N]-q[x])**2*(p[(x+1)%N]**2-p[x]**2) for x in range(N))
    dQ=sp.expand(sum(p[x]*sp.diff(Q,q[x]) for x in range(N)))
    quartic=sp.expand(sum(p[x]*sp.diff(dQ,q[x]) for x in range(N)))
    target=6*gg/sp.sqrt(V)*sum((p[(x+1)%N]**3*p[x]-p[(x+1)%N]*p[x]**3) for x in range(N))
    check(sp.expand(quartic-target)==0,'symbolic_checks',f'quartic_L2Q_N{N}')

# Exact Wick of cycle-edge fourth-chaos fields, and their force derivatives.
# T=2 avoids floating-point cancellation and tests the entire combinatorial proof.
for N in (3,4,5):
    p=sp.symbols('p:'+str(N)); G=sp.symbols('G:'+str(N)); T=sp.Integer(2)
    H3=lambda x:x**3-3*T*x
    H2=lambda x:x**2-T
    f=[]; h=[]
    for x in range(N):
        y=(x+1)%N
        f.append(H3(p[y])*p[x]-H3(p[x])*p[y])
        h.append(G[x]*(H3(p[y])-3*H2(p[x])*p[y])
                +G[y]*(3*H2(p[y])*p[x]-H3(p[x])))
    for i in range(N):
        check(sp.simplify(wick(f[i]**2,p,T)-12*T**4)==0,'symbolic_checks',f'Phi_Wick_diagonal_N{N}_{i}')
        check(sp.simplify(wick(h[i]**2,p,T)-24*T**3*(G[i]**2+G[(i+1)%N]**2))==0,
              'symbolic_checks',f'Lphi_Wick_diagonal_N{N}_{i}')
        for j in range(i+1,N):
            check(wick(f[i]*f[j],p,T)==0,'symbolic_checks',f'Phi_Wick_off_N{N}_{i}_{j}')
            if j==(i+1)%N:
                expected=-6*T**3*G[i]*G[(i+2)%N]
            elif i==(j+1)%N:
                expected=-6*T**3*G[j]*G[(j+2)%N]
            else:
                expected=0
            check(sp.simplify(wick(h[i]*h[j],p,T)-expected)==0,
                  'symbolic_checks',f'Lphi_Wick_off_N{N}_{i}_{j}')
    check(sp.simplify(wick(sum(f)**2,p,T)-12*N*T**4)==0,'symbolic_checks',f'Phi_total_N{N}')
    check(sp.simplify(wick(sum(h)**2,p,T)-T**3*(48*sum(a*a for a in G)-12*sum(G[x]*G[(x+2)%N] for x in range(N))))==0,
          'symbolic_checks',f'Lphi_total_N{N}')

# Original three-dimensional graph geometry, including reflected seam.
def graph(N, twisted):
    S=[]
    for i in range(N):
      for j in range(N):
       for k in range(N):
        S.append(((i+1)*N+j)*N+k if i<N-1 else ((-j)%N if twisted else j)*N+k)
    return np.asarray(S,dtype=np.int64)

rng=np.random.default_rng(18120261110)
for N in (3,4,5):
 for twisted in (False,True):
  S=graph(N,twisted); V=N**3
  check(len(set(S.tolist()))==V,'algebraic_numeric_checks',f'S_bijective_N{N}_tw{twisted}')
  check(all(S[S[x]]!=x for x in range(V)),'algebraic_numeric_checks',f'no_2cycle_N{N}_tw{twisted}')
  g=.41; T=1.3
  for rep in range(5):
    p=rng.normal(size=V)*np.sqrt(T)
    H3=p**3-3*T*p
    f=H3[S]*p-H3*p[S]
    phi=6*g/np.sqrt(V)*np.sum(f)
    phi_raw=6*g/np.sqrt(V)*np.sum(p[S]**3*p-p[S]*p**3)
    check(abs(phi-phi_raw)<1.e-8*(1+abs(phi)), 'algebraic_numeric_checks',f'phi_Wick_N{N}_t{twisted}_r{rep}')
    G=rng.normal(size=V)
    A=H3[S]-3*(p*p-T)*p[S]
    B=3*(p[S]**2-T)*p-H3
    Lphi=-(6*g/np.sqrt(V))*np.sum(G*A+G[S]*B)
    # Central-difference derivative along the exact Hamiltonian vector field:
    ep=2.e-5
    def phival(pvec):
      hh=pvec**3-3*T*pvec
      return (6*g/np.sqrt(V))*np.sum(hh[S]*pvec-hh*pvec[S])
    Lphi_cd=(phival(p-ep*G)-phival(p+ep*G))/(2*ep)
    check(abs(Lphi-Lphi_cd)<2e-7*(1+abs(Lphi)), 'algebraic_numeric_checks',f'Liouville_phi_N{N}_t{twisted}_r{rep}')

# Numerical Gram identity for admissible positive S2,A2,A4 and known C:
for rep in range(30):
 S2=0.1+rng.random()*10
 A2=1+rng.random()*10
 A4=1+rng.random()*10
 C=np.sqrt(A2*A4)*(0.1+0.85*rng.random())
 det=A2*A4-C*C
 mat=np.array([[A2,-C],[-C,A4]])
 v=np.array([-S2,0.])
 original=S2*S2/A2
 enhanced=v@np.linalg.solve(mat,v)
 check(np.isclose(enhanced-original,S2*S2*C*C/(A2*det),rtol=1e-11),
       'algebraic_numeric_checks',f'Gram_schur_{rep}')
 check(enhanced>original,'algebraic_numeric_checks',f'Gram_strict_gain_{rep}')

# Secondary MC diagnostic of the exact (conditional) Gaussian force norm
# from the original 3D successor; not used in proof.
for twisted in (False, True):
 N=3; S=graph(N,twisted); V=N**3; T=1.3; g=.41
 G=rng.normal(size=V)
 B=40000
 p=rng.normal(size=(B,V))*np.sqrt(T)
 H3=p**3-3*T*p
 A=H3[:,S]-3*(p*p-T)*p[:,S]
 Bb=3*(p[:,S]**2-T)*p-H3
 Lphi=-(6*g/np.sqrt(V))*np.sum(G*A+G[S]*Bb,axis=1)
 predicted=432*g*g*T**3*(4*np.mean(G**2)-np.mean(G*G[S[S]]))
 measured=np.mean(Lphi**2)
 check(abs(measured-predicted)/predicted<0.065,'mc_diagnostics',f'conditional_Gaussian_Lphi_tw{twisted}')

out=Path(__file__).with_name('V181_VERIFICATION.json')
out.write_text(json.dumps(RESULTS,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(RESULTS,ensure_ascii=False,indent=2))
