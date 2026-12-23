#!/usr/bin/env python3
"""R7 finite exact regression tests and rational cubic-deficit certificate.

The universal claims have proofs in Main.tex and Supplementary.tex. This
script audits their small-dimensional special cases, a non-SIC negative
control, and the exact inference from the independently re-run R6 interval
certificate. No floating point participates in acceptance.
"""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
I, s3 = sp.I, sp.sqrt(3)

def exact(M):
    return M.applyfunc(sp.simplify)

def xz(d):
    w = -1 if d == 2 else (-1 + I*s3)/2
    X = sp.zeros(d)
    for j in range(d):
        X[(j+1)%d,j] = 1
    Z = sp.diag(*[sp.simplify(w**j) for j in range(d)])
    return {(p,q): exact(X**p * Z**q) for p in range(d) for q in range(d)}

def audit_exact_sic(P):
    d = P.rows
    ops=xz(d)
    c = sp.sqrt(d+1)
    A=sp.zeros(d)
    coeffs={}
    for (p,q),U in ops.items():
        if (p,q)==(0,0): continue
        b=sp.simplify(sp.trace(U.conjugate().T*P))
        assert sp.simplify(b*sp.conjugate(b)-sp.Rational(1,d+1))==0, (d,p,q,b)
        u=sp.simplify(c*b)
        assert sp.simplify(u*sp.conjugate(u)-1)==0
        coeffs[(p,q)] = u
        A += u*U
    A=exact(A)
    B=exact((sp.eye(d)+A/c)/d)
    assert exact(B-P)==sp.zeros(d)
    assert exact(A-A.conjugate().T)==sp.zeros(d)
    assert sp.simplify(sp.trace(A))==0
    assert sp.simplify(sp.trace(A*A)-d*(d*d-1))==0
    assert sp.simplify(sp.trace(A**3)-d*(d-1)*(d-2)*c**3)==0
    # Independently compute the phase-cubic sum in the UNCORRECTED X^p Z^q convention.
    phase = sp.Integer(0)
    w = -1 if d == 2 else (-1+I*s3)/2
    for (p,q),a in coeffs.items():
        for (r,s),b in coeffs.items():
            v=(-p-r)%d; z=(-q-s)%d
            if (v,z)==(0,0): continue
            phase += a*b*coeffs[(v,z)]*w**((q*r+(q+s)*v)%d)
    assert sp.simplify(sp.trace(A**3)-d*sp.simplify(phase))==0
    return {'dimension':d,'cubic_maximum':str(sp.simplify(sp.trace(A**3))),
            'phase_polynomial_certificate':True,'rank_one_exact':True}

P2=sp.Matrix([[3+s3,s3*(1-I)],[s3*(1+I),3-s3]])/6
P3=sp.Matrix([[0,0,0],[0,sp.Rational(1,2),sp.Rational(-1,2)],
              [0,sp.Rational(-1,2),sp.Rational(1,2)]])
assert exact(P2*P2-P2)==sp.zeros(2)
assert exact(P3*P3-P3)==sp.zeros(3)
results=[audit_exact_sic(P2),audit_exact_sic(P3)]

# Non-SIC, yet ALL phase coefficients remain unimodular: flip both paired
# coefficients for g=(1,0) and g=(2,0) of the d=3 Hesse phase skeleton.
X=xz(3)[(1,0)]
A3=exact(2*(3*P3-sp.eye(3)))
Aprime=exact(A3+2*(X+X**2))
Bprime=exact((sp.eye(3)+Aprime/2)/3)
assert exact(Aprime-sp.Matrix([[-2,2,2],[2,1,-1],[2,-1,1]]))==sp.zeros(3)
assert sp.trace(Bprime)==1 and sp.trace(Bprime**2)==1
assert Bprime.eigenvals()=={sp.Rational(-1,3):1,sp.Rational(2,3):2}
assert sp.simplify(1-sp.trace(Bprime**3))==sp.Rational(4,9)
assert sp.trace(Aprime**3)==sp.Integer(-48) # -? check via tests
assert sp.Integer(-48)<sp.Integer(3*2*1*8) # d3 upper 48
# Exact non-Morse flat phase direction through the Hesse SIC.
# Original Hesse phase pair u_(1,0)=u_(2,0)=-1; preserve conjugation
# by replacing these with -t and -1/t on |t|=1.
t = sp.Symbol('t', nonzero=True)
At = 2*(3*P3-sp.eye(3)) + (1-t)*X + (1-1/t)*X**2
Bt = (sp.eye(3)+At/2)/3
Dt = sp.factor(1-sp.trace(Bt**3))
target = (t-1)**4*(t*t+4*t+1)/(72*t**3)
assert sp.factor(Dt-target)==0
assert sp.factor(Dt.subs(t,-1))==sp.Rational(4,9)
assert sp.factor(Dt.subs(t,1))==0
results.append({'dimension':3, 'phase_flatness':'exact 4th order in theta',
                'Laurent_delta':str(target),
                'trigonometric_delta':'(4/9) sin(theta/2)^4 (2+cos(theta))',
                'leading_local_coefficient':'theta^4/12'})

results.append({'dimension':3,'negative_control':'paired phase sign flip',
                'cubic_deficit':'4/9','B_spectrum':['-1/3','2/3','2/3']})

# Recheck ALL 35 certified rational upper bounds produced by R6's exact field verifier.
path=ROOT/'certificates/r6_d6_rational_interval_exact.json'
source=json.loads(path.read_text())
assert source['dimension']==6 and source['num_nonidentity_overlaps']==35
assert len(source['overlap_error_coefficients'])==35
bracket_l=F(source['sqrt3_lower']); bracket_u=F(source['sqrt3_upper'])
assert bracket_l>0 and bracket_l*bracket_l<3<bracket_u*bracket_u
maxupper=F(0)
for row in source['overlap_error_coefficients']:
    a,b=F(row['a']),F(row['b'])
    exact_upper=max(abs(a+b*bracket_l),abs(a+b*bracket_u))
    assert exact_upper==F(row['certified_abs_upper'])
    assert exact_upper<F(1,10**95),row['label']
    maxupper=max(maxupper,exact_upper)
assert maxupper<F(1,10**95)
# General bridge: s=||B-P||_F^2 <= (d+1)/d V <= 245/(6*10^190).
Vbound=F(35,10**190)
sbound=F(7,6)*Vbound
sqrt_sbound=F(7,10**95)
assert sbound<sqrt_sbound**2
Delta_bound=(F(3,2)+sqrt_sbound)*sbound
assert Delta_bound<F(62,10**190)
results.append({'dimension':6,'original_interval_bound':'all 35 |f_g| < 10^-95',
                's_upper_strict':str(sbound), 'sqrt_s_upper_strict':str(sqrt_sbound),
                'cubic_deficit_upper_strict':str(Delta_bound),
                'simplified_cubic_deficit_strict':'Delta_6 < 62 * 10^-190',
                'R6_input_SHA256':source['input_sha256'],
                'R6_certificate_SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),
                'interpretation':'Phase-projected B may or may not be exactly rank one; no exact d=6 SIC claimed'})
out={'verifier':'R7 exact symbolic and rational cubic checks',
     'status':'PASS', 'theorem_scope':'all-d analytic proof in Main.tex; tests finite',
     'results':results}
(ROOT/'certificates/r7_cubic_exact.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
