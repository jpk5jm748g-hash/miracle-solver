#!/usr/bin/env python3
"""Deterministic algebra/scale audit for V156 (not a mixing simulation)."""
import json
from pathlib import Path
import sympy as sp

N, L, u, A, c, C, p, lam, eta, eps = sp.symbols('N L u A c C p lam eta eps', positive=True)
checks=[]
def assert_zero(name, expression):
    residual=sp.simplify(sp.expand_power_base(expression,force=True))
    if residual != 0:
        raise AssertionError(f'{name}: {residual}')
    checks.append({'name':name,'outcome':'PASS','residual':'0'})

R=N/(L*u)
ell=A*(N/u+L**sp.Rational(3,2))
exponent=C*R*sp.sqrt(L)-c*ell/(2*sp.sqrt(L))
expected=(C-A*c/2)*N/(u*sp.sqrt(L))-A*c*L/2
assert_zero('genuine-seam exponent identity',exponent-expected)

cone= L + R*sp.sqrt(L)
assert_zero('conical propagation radius',cone-(L+N/(u*sp.sqrt(L))))
assert_zero('strip-fraction algebra',ell/N-A*(1/u+L**sp.Rational(3,2)/N))

u_lambda=lam/(2*sp.log(lam))
eta_lambda=lam*L/N
R_lambda=N/(L*u_lambda)
assert_zero('normalized Abel regulator-window product',eta_lambda*R_lambda-2*sp.log(lam))
assert_zero('normalized reflected strip comparison',1/u_lambda-2*sp.log(lam)/lam)

u_end=eta*N/(2*L**2)
R_end=N/(L*u_end)
assert_zero('endpoint clock identity',R_end-2*L/eta)
assert_zero('endpoint Abel tail identity',eta*R_end-2*L)
assert_zero('endpoint leading error identity',1/(u_end*eta)-2*L**2/(N*eta**2))

eta_special=N**sp.Rational(-1,2)*L**(1+eps)
assert_zero('critical reflected leading log rate',2*L**2/(N*eta_special**2)-2*L**(-2*eps))
assert_zero('critical reflected secondary remainder',L**sp.Rational(3,2)/(N*eta_special)-N**sp.Rational(-1,2)*L**(sp.Rational(1,2)-eps))
assert_zero('critical reflected tail remainder',N**(-2)/eta_special-N**sp.Rational(-3,2)*L**(-1-eps))

# Finite illustrative inequalities check the *algebraic threshold choice*
# only: the actual Hamiltonian constants are not being numerically estimated.
for ph, Ch, ch, Kh in [(1.,1.5,.5,2.),(5.,2.4,.3,4.),(12.,.8,.7,1.)]:
    Ah=max(4*Ch/ch,2*(ph+60)/ch,4*Kh,1.)
    assert Ch-Ah*ch/2 <= 0
    assert Ah*ch/2 >= ph+60
    checks.append({'name':f'abstract envelope threshold p={ph}, C={Ch}, c={ch}',
                   'outcome':'PASS','A_example':Ah,
                   'note':'Tests only a consequence of the displayed A threshold'})

out={'version':'V156','verification_scope':'Symbolic identities and abstract envelope constants only',
     'claims_not_verified':'No original-flow time-mixing, positive DC, Drude zero, or N^2 hydrodynamics verified',
     'count':len(checks),'checks':checks}
Path('V156_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print('V156 symbolic/scale checks PASS:',len(checks))
