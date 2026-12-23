#!/usr/bin/env python3
"""Exact R4 integral identities and interaction-ledger coefficient audit.
No finite-size numerical inference is made from this script.
"""
import json
from pathlib import Path
import sympy as sp
x=sp.symbols('x',real=True)
p=sp.pi
# Dimensionless F_a/(epsilon*T), P_a/(epsilon*T^2), K_ab/(epsilon^2*T^2)
f1=sp.cos(4*p*x)
f2a=sp.sin(4*p*x)
f2b=-sp.sin(4*p*x)
F1=sp.sin(4*p*x)/(4*p)
F2a=(1-sp.cos(4*p*x))/(4*p)
F2b=-F2a
P1=(1-sp.cos(4*p*x))/(16*p*p)
P2a=(x-sp.sin(4*p*x)/(4*p))/(4*p)
P2b=(1-x+sp.sin(4*p*x)/(4*p))/(4*p)
K11=F1*F1/2
K22a=F2a*F2a/2
K22b=K22a
K12a=x/(8*p)-sp.sin(8*p*x)/(64*p*p)
K12b=(1-x)/(8*p)+sp.sin(8*p*x)/(64*p*p)
K21a=F1*F2a-K12a
K21b=F1*F2b-K12b
Int=lambda a,b:sp.simplify(sp.integrate(a,(x,0,sp.Rational(1,2)))+sp.integrate(b,(x,sp.Rational(1,2),1)))
checks={
 'f1_mean':Int(f1,f1),
 'f2_mean':Int(f2a,f2b),
 'F1_mean':Int(F1,F1),
 'F2_mean':Int(F2a,F2b),
 'K11_end':sp.simplify(K11.subs(x,1)),
 'K12_end':sp.simplify(K12b.subs(x,1)),
 'K21_end':sp.simplify(K21b.subs(x,1)),
 'K22_end':sp.simplify(K22b.subs(x,1)),
 'P1_abs_integral':Int(P1,P1),
 'P2_abs_integral':Int(P2a,P2b),
 'K11_abs_integral':Int(K11,K11),
 'K22_abs_integral':Int(K22a,K22b),
 'K12_abs_integral':Int(K12a,K12b),
 'F1F2_abs_integral':sp.simplify(2*sp.integrate(F1*F2a,(x,0,sp.Rational(1,4)))+2*sp.integrate(-F1*F2a,(x,sp.Rational(1,4),sp.Rational(1,2)))),
 'K21_integral_without_abs':Int(K21a,K21b),
 'F1_endpoint':F1.subs(x,1),
 'F2_endpoint':F2b.subs(x,1),
 'P1_endpoint':P1.subs(x,1),
 'P2_endpoint':P2b.subs(x,1)
}
expected={
 'f1_mean':0,'f2_mean':0,'F1_mean':0,'F2_mean':0,
 'K11_end':0,'K12_end':0,'K21_end':0,'K22_end':0,
 'P1_abs_integral':1/(16*p*p),'P2_abs_integral':1/(16*p),
 'K11_abs_integral':1/(64*p*p),'K22_abs_integral':3/(64*p*p),
 'K12_abs_integral':1/(32*p),'F1F2_abs_integral':1/(8*p*p*p),
 'K21_integral_without_abs':-1/(32*p),'F1_endpoint':0,'F2_endpoint':0,'P1_endpoint':0,'P2_endpoint':0
}
for name,desired in expected.items():
    d=sp.simplify(checks[name]-desired)
    assert d==0,(name,sp.srepr(d))
constants={
    'P_sum':sp.simplify(checks['P1_abs_integral']+checks['P2_abs_integral']),
    'K_sum_upper':sp.simplify(checks['K11_abs_integral']+checks['K22_abs_integral']+2*checks['K12_abs_integral']+checks['F1F2_abs_integral']),
    'C4_linear':sp.simplify(480*(checks['P1_abs_integral']+checks['P2_abs_integral'])),
    'C4_quadratic':sp.simplify(288*(checks['K11_abs_integral']+checks['K22_abs_integral']+2*checks['K12_abs_integral']+checks['F1F2_abs_integral']))
}
output={'status':'PASS','check_count':len(checks),'identity_checks':{k:str(v) for k,v in checks.items()},'constants':{k:str(v) for k,v in constants.items()},'approximations':{k:float(sp.N(v,16)) for k,v in constants.items()},'note':'The K21 L1 norm is bounded by |F1F2|+K12; no exact value asserted.'}
root=Path(__file__).resolve().parents[1]
(root/'results'/'symbolic_audit_r4.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
