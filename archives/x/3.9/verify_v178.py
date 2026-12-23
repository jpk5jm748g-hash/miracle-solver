#!/usr/bin/env python3
"""Exact algebraic verification of V178 low-chaos identities; no mixing/DC inference."""
from __future__ import annotations
import json, sympy as s
from pathlib import Path
q1,q2,p1,p2,T,nu2,Om2,g = s.symbols('q1 q2 p1 p2 T nu2 Om2 g', real=True)
q=(q1,q2); p=(p1,p2)
U=nu2*(q1*q1+q2*q2)/2+Om2*(q1-q2)**2/2+g*(q1-q2)**4/4
checks=[]
def test(name,expr):
    val=s.expand(expr)
    assert s.simplify(val)==0, (name, val)
    checks.append(name)
def W(poly):
    """Integrate polynomial in p over exactly centered independent Gaussian N(0,T)."""
    poly=s.Poly(s.expand(poly),p1,p2)
    out=0
    for (n1,n2),c in poly.terms():
        if n1%2 or n2%2:continue
        def mom(n):return (s.factorial2(n-1) if n else 1)*T**(n//2)
        out+=c*mom(n1)*mom(n2)
    return s.expand(out)
def L(F):
    return s.expand(sum(p[i]*s.diff(F,q[i])-s.diff(U,q[i])*s.diff(F,p[i]) for i in range(2)))
H2={(0,0):p1**2-T,(0,1):p1*p2,(1,1):p2**2-T}
H3={(0,0,0):p1**3-3*T*p1,(0,0,1):p1**2*p2-T*p2,(0,1,1):p1*p2**2-T*p1,(1,1,1):p2**3-3*T*p2}
b=[q1**2+2*q2, q1*q2-q2**2]
c={ (0,0,0):q1, (0,0,1):q2, (0,1,1):q1*q2, (1,1,1):1 }
def cc(i,j,k):return c[tuple(sorted((i,j,k)))]
F1=p1*b[0]+p2*b[1]
F3=(c[(0,0,0)]*H3[(0,0,0)]+3*c[(0,0,1)]*H3[(0,0,1)]
     +3*c[(0,1,1)]*H3[(0,1,1)]+c[(1,1,1)]*H3[(1,1,1)])/6
F5=(q1+q2)*(p1**5-10*T*p1**3+15*T**2*p1)
for name,fn in [('first_and_third',F1+F3),('first_third_fifth',F1+F3+F5)]:
    act=L(fn)
    zero=T*sum(s.diff(b[i],q[i]) for i in range(2))-sum(s.diff(U,q[i])*b[i] for i in range(2))
    test(name+'_zero', W(act)-zero)
    for (i,j),h in H2.items():
        right=s.diff(b[i],q[j])+s.diff(b[j],q[i])+sum(T*s.diff(cc(k,i,j),q[k])-s.diff(U,q[k])*cc(k,i,j) for k in range(2))
        test(name+f'_second_{i}_{j}', W(act*h)/T**2-right)

# The actual 2-DOF harmonic angular-momentum invariant; with/without a higher-chaos factor.
Lrot=q1*p2-q2*p1
U0=nu2*(q1*q1+q2*q2)/2
sugg=s.expand(Lrot*(p1**2+p2**2+nu2*(q1**2+q2**2))/2)
Lrot_action=lambda f:s.expand(p1*s.diff(f,q1)+p2*s.diff(f,q2)-nu2*q1*s.diff(f,p1)-nu2*q2*s.diff(f,p2))
test('harmonic_angular_momentum_invariant',Lrot_action(Lrot))
test('harmonic_angular_momentum_times_energy_invariant',Lrot_action(sugg))
test('harmonic_Lrot_third_chaos_zero',W(Lrot*H3[(0,0,0)]))
assert s.simplify(W(sugg*H3[(0,0,1)])) != 0
checks.append('harmonic_Lrot_energy_third_chaos_nonzero')

# Original polynomial forces: a solenoidal field can have nonzero strain.
bv=[s.diff(U,q2),-s.diff(U,q1)]
test('quartic_soliton_divergence_free',s.diff(bv[0],q1)+s.diff(bv[1],q2))
test('quartic_soliton_tangent_to_energy',bv[0]*s.diff(U,q1)+bv[1]*s.diff(U,q2))
test('quartic_soliton_nonzero_strain',s.diff(bv[0],q1)+Om2+3*g*(q1-q2)**2)

# Exact harmonic Gaussian Bochner identity for a genuine Killing rotation.
A=s.Matrix([[0,-1],[1,0]]);bd=A*s.Matrix([q1,q2]);Db=bd.jacobian(s.Matrix([q1,q2]))
gradnorm=s.trace(Db.T*Db)
hessU=s.hessian(U0,(q1,q2))
weighted_curvature=s.expand((bd.T*hessU*bd)[0]/T)
def gauss_q(poly):
    pol=s.Poly(s.expand(poly).subs({q1:p1,q2:p2},simultaneous=True),p1,p2)
    v=T/nu2
    out=0
    for (n1,n2),coef in pol.terms():
        if n1%2 or n2%2: continue
        def moment(n):return (s.factorial2(n-1) if n else 1)*v**(n//2)
        out+=coef*moment(n1)*moment(n2)
    return s.expand(out)
test('harmonic_bocher_rotation', gradnorm-gauss_q(weighted_curvature))

# E.g., with no third chaos, F1 has nonzero second projection for quartic rotation.
noninv=s.expand(bv[0]*p1+bv[1]*p2)
assert s.expand(W(L(noninv)*H2[(0,0)])) != 0
checks.append('solenoidal_b_without_H3_fails_invariance')

report={'version':'V178','system':'Gaussian Hermite Wick identities from actual Liouvillian','exact_symbolic_checks':len(checks),'checks':checks,'status':'PASS','does_not_certify':['bulk D_g=0','positive DC','N^2 Fourier law','bulk invariant Hilbert convergence']}
path=Path(__file__).with_name('V178_VERIFICATION.json')
path.write_text(json.dumps(report,indent=2))
print('V178 exact symbolic:',len(checks),'PASS')
