#!/usr/bin/env python3
"""Exact symbolic, dimension-free R3 coefficient and moment audit.

This is an independent arithmetic checker; it does not prove operator
inequalities.  The operator-norm/commutator proofs are in main.tex.
"""
import json
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]

x=sp.Symbol('x',real=True)
eps,j,b,J,T=sp.symbols('epsilon j b J T',nonnegative=True)
r=sp.Rational
xs=[r(0),r(1,4),r(3,4),r(1)]
fs=[x,r(1,2)-x,x-1]
ps=[x*x/2,x/2-x*x/2-r(1,16),(1-x)**2/2]

def integ(pieces):
    return sp.factor(sum(sp.integrate(piece,(x,xs[i],xs[i+1])) for i,piece in enumerate(pieces)))

assert sp.simplify(integ(ps)-r(1,32))==0
assert sp.simplify(integ([z*z for z in fs])-r(1,48))==0
for u in (r(0),r(1,4),r(1,2),r(3,4),r(1)):
    val=ps[0].subs(x,u) if u<r(1,4) else ps[1].subs(x,u) if u<r(3,4) else ps[2].subs(x,u)
    assert 0<=val<=r(1,16)
# All commutator coefficients from 2(p+q)*a*b, with supports tracked.
commC=2*(1+2)*b*j
commA=2*(2+2)*j*commC
commB=2*(1+2)*b*commC
HA=2*(2+3)*J*commA
HB=2*(2+2)*J*commB
C_sym=sp.expand((HA*eps*r(1,32)+HB*eps*eps*r(1,96)).subs(J,j+eps*b))
expectedC=15*eps*b*j*j*(j+eps*b)+3*eps*eps*b*b*j*(j+eps*b)
assert sp.simplify(C_sym-expectedC)==0
# Four G-pulse commutators, g=2J
G_H0=2*(2+2)*(2*J)*j
G_C=2*(2+2)*(2*J)*commC
G_A=2*(2+3)*(2*J)*commA
G_B=2*(2+2)*(2*J)*commB
B_delta=sp.expand(3*(G_H0+eps*T*r(1,4)*G_C+eps*T*T*r(1,16)*G_A+
                    eps*eps*T*T*r(1,32)*G_B))
expectedB=48*J*j+72*eps*J*b*j*T+180*eps*J*b*j*j*T*T+54*eps*eps*J*b*b*j*T*T
assert sp.simplify(B_delta-expectedB)==0
# Single-rung noise operator bound by 2*c times a local interaction norm.
W=sp.expand(2*j+eps*T*r(1,4)*(2*commC)+eps*T*T*r(1,16)*(2*commA)+
            eps*eps*T*T*r(1,32)*(2*commB))
expectedW=2*j+3*eps*b*j*T+6*eps*b*j*j*T*T+r(9,4)*eps*eps*b*b*j*T*T
assert sp.simplify(W-expectedW)==0
checks={'symbolic_verification':'PASS',
 'integral_P_over_T3epsilon':str(integ(ps)),
 'integral_F2_over_T3epsilon2':str(integ([z*z for z in fs])),
 'primitive_P_max_over_epsilonT2':'1/16',
 'primitive_F_max_over_epsilonT':'1/4',
 'C_sym_general':str(expectedC),
 'pulse_B_general':str(expectedB),
 'noise_W_general':str(expectedW),
 'commutator_bounds':{'C':str(commC),'A':str(commA),'B':str(commB),
     'with_H_A':str(HA),'with_H_B':str(HB),
     'G_H0':str(G_H0),'G_C':str(G_C),'G_A':str(G_A),'G_B':str(G_B)},
 'note':'Symbolic arithmetic verification is not an interval proof of finite-dimensional solver outputs.'}
out=ROOT/'results'/'symbolic_audit_r3.json'
out.write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
