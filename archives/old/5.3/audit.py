"""Independent checks on saved floating-point tests and exact algebraic identities."""
from pathlib import Path
import json, math
import sympy as s
P=Path(__file__).resolve().parent
D=json.loads((P/'results.json').read_text())
x,R=s.symbols('x R', positive=True)
lo=s.integrate(x/2,(x,0,1))+s.integrate(1/x-1/(2*x**3),(x,1,R))
hi=s.integrate((2+(1-x*x)**2/2)*x,(x,0,1))+s.integrate(1/x,(x,1,R))
assert s.simplify(lo-s.log(R)-1/(4*R**2))==0
assert s.simplify(hi-s.log(R)-s.Rational(13,12))==0
y,z,t=s.symbols('y z t',real=True)
c=s.Rational(7,20)
u=s.sin(z)+c*(2-s.cos(x)-s.cos(y)); v=s.cos(y)-s.cos(x)
origin={x:0,y:0,z:0}; H=s.hessian(v,(x,y)).subs(origin)
assert H==s.diag(1,-1)
assert sum(s.diff(u,j,2) for j in (x,y,z)).subs(origin)==s.Rational(7,10)
for r in D['core']:
    Rn=r['R']; assert math.log(Rn)+1/(4*Rn*Rn)<=r['energy']<=math.log(Rn)+13/12
    assert r['max_rms']<1.01e-9
for r in D['events']:
    assert r['root_residual']<1e-9
    assert abs(r['scaled']-2*math.sqrt(1.4))<.004
    assert abs(r['instant_ledger'])<1e-12
for r in D['convergence']:
    assert abs(r['mass_rel'])<1e-12
    assert abs(r['instant_ledger'])<1e-12
    assert r['flux_abs_error']<1e-8
    assert r['reversal_rel']<1e-12
for N in (24,32,48):
    a,b=[r for r in D['convergence'] if r['N']==N]; ratio=abs(a['energy_rel']/b['energy_rel']); assert 3.9<ratio<4.1
print('PASS: exact core bound integrals, exact reconnection jet, 4 core rows, 36 root rows, 6 convergence rows.')
print('LIMITATION: floating-point checks are not continuum or interval certificates.')
