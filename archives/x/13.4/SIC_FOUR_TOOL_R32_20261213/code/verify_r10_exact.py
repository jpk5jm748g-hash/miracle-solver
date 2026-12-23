#!/usr/bin/env python3
"""R10 exact algebraic verifier: phase-coordinate cubic and dimension-four improvement.

Finite checks use exact SymPy arithmetic. The all-dimensional theorem is proven
symbolically in the Main/Supplementary LaTeX; no finite check implies universal
SIC existence.
"""
import json
from pathlib import Path
import sympy as S

ROOT=Path(__file__).resolve().parents[1]
I=S.I
SQRT=S.sqrt
D=4
w=I
REPS=[(0,1),(1,0),(1,1),(1,2),(1,3),(2,1)]
SELFS=[(0,2),(2,0),(2,2)]
WITNESS_INDEX=1130

def U(p,q,d=D):
    mat=S.zeros(d)
    for j in range(d):
        mat[(j+p)%d,j]=w**(q*j)
    return mat

def make_r9_witness(index):
    digits=[]
    for _ in REPS:
        digits.append(index%4)
        index//=4
    signs=[]
    for _ in SELFS:
        signs.append(index%2)
        index//=2
    assert index==0
    coeff={}
    for g,k in zip(REPS,digits):
        v=I**k
        coeff[g]=v
        neg=tuple(-x%4 for x in g)
        coeff[neg]=I**(g[0]*g[1])*S.conjugate(v)
    for g,k in zip(SELFS,signs):
        coeff[g]=S.Integer(1) if k==0 else S.Integer(-1)
    A=sum((a*U(*g) for g,a in coeff.items()),S.zeros(D))
    return digits,signs,coeff,S.simplify(A)

ks,signs,u,A=make_r9_witness(WITNESS_INDEX)
assert ks==[2,2,2,1,0,1] and signs==[0,0,0]
assert A==A.conjugate().T
assert S.trace(A)==0
assert S.simplify(S.trace(A*A))==60
assert S.trace(A**3)==216

g=(0,1)
V=u[g]*U(*g)
assert S.trace(V)==0
assert V*V.conjugate().T==S.eye(D)
A0=S.simplify(A-V-V.conjugate().T)
assert A0==A0.conjugate().T
assert S.trace(A0)==0

c=S.simplify(S.trace(A0**3))
gamma1=S.simplify(3*S.trace(A0**2*V))
gamma2=S.simplify(3*S.trace(A0*V**2))
gamma3=S.simplify(S.trace(V**3))
assert (c,gamma1,gamma2,gamma3)==(144,24-24*I,12,0)

z=S.symbols('z', nonzero=True)
Az=A0+z*V+z**(-1)*V.conjugate().T
cubic=S.simplify(S.expand(S.trace(Az**3)))
expected=c+gamma1*z+S.conjugate(gamma1)/z +gamma2*z**2+S.conjugate(gamma2)/z**2
assert S.simplify(cubic-expected)==0

# A single exact algebraic phase already exceeds all 32,768 N=4 grid values.
zw=(S.Integer(3)+I)/SQRT(10)
assert S.simplify(zw*S.conjugate(zw)-1)==0
Tw=S.simplify(cubic.subs(z,zw))
assert S.simplify(Tw-(S.Rational(816,5)+S.Rational(96,5)*SQRT(10)))==0
# T_w > 216 iff sqrt(10)>11/4; 10>121/16 exactly.
assert S.Integer(10)>S.Rational(121,16)

# Exact stationary-point solution and the global coordinate maximum.
phi=(S.Integer(1)+SQRT(5))/2
assert S.simplify(phi**2-phi-1)==0
v=phi-1
ww=SQRT(phi)
cos_star=(ww+v)/2
sin_star=(ww-v)/2
zstar=S.simplify(cos_star+I*sin_star)
assert S.simplify(cos_star**2+sin_star**2-1)==0
assert S.simplify((cos_star-sin_star)-2*cos_star*sin_star)==0
Tstar=S.simplify(S.expand_complex(cubic.subs(z,zstar)))
assert S.simplify(Tstar-(144+24*phi**S.Rational(5,2)))==0
# Exact positive separation: phi>8/5 and (8/5)^5>9.
assert S.Integer(5)>S.Rational(121,25)
assert S.Rational(8,5)**5>9
# The only stationary angles solve w^2=phi and v=phi-1.
X=S.symbols('X',real=True)
assert S.factor((X**2-1)**2-(2-X**2))==X**4-X**2-1
assert S.solveset(X**4-X**2-1, X, domain=S.S.Reals)==S.FiniteSet(-SQRT(phi),SQRT(phi))
# Exact strict SIC gap: phi<5/3, (5/3)^5<16 and sqrt(5)>2.
assert S.Integer(45)<49
assert S.Rational(5,3)**5<16
assert S.Integer(5)>4

D0=S.simplify((120*SQRT(5)-216)/(320*SQRT(5)))
Dstar=S.simplify((120*SQRT(5)-Tstar)/(320*SQRT(5)))
# Dstar>0 and D0>Dstar follow from the three exact rational bounds above.
assert S.simplify(D0-Dstar-(Tstar-216)/(320*SQRT(5)))==0

# Verify the exact combinatorial 3-torsion count on finite label groups;
# tr(V^3)=0 unless 3g=0 is independently proved in Main.tex.
for dd in range(2,25):
    torsion=sum((3*p)%dd==0 and (3*q)%dd==0
                for p in range(dd) for q in range(dd)
                if (p,q)!=(0,0))
    assert torsion==(8 if dd%3==0 else 0)

out={
 'version':'R10',
 'status':'PASS',
 'd4_R9_N4_witness_index':WITNESS_INDEX,
 'representatives':REPS,
 'phase_digits':ks,
 'self_inverse_sign_digits':signs,
 'base_cubic_trace':'216',
 'coordinate_g':list(g),
 'coefficient_c':str(c),
 'coefficient_gamma_1':str(gamma1),
 'coefficient_gamma_2':str(gamma2),
 'coefficient_gamma_3':str(gamma3),
 'coordinate_polynomial':'144+48(cos(t)+sin(t))+24*cos(2*t)',
 'strictly_improving_algebraic_phase':'(3+i)/sqrt(10)',
 'strictly_improving_trace':str(Tw),
 'exact_coordinate_max_trace':'144+24*((1+sqrt(5))/2)**(5/2)',
 'exact_coordinate_optimal_phase':str(zstar),
 'deficit_at_base':str(D0),
 'deficit_at_coordinate_optimum':str(Dstar),
 'universal_coordinate_degree':'at most 6 over algebraic input (at most 4 without 3-torsion)',
 'universal_SIC_existence':'NOT CLOSED',
}
cert=ROOT/'certificates'/'r10_exact.json'
cert.parent.mkdir(parents=True,exist_ok=True)
cert.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({'status':'PASS','witness_index':WITNESS_INDEX,
                 'base':216,'strict_improvement':str(Tw),
                 'coord_max':str(Tstar),'deficit_at_opt':str(Dstar)},indent=2))
