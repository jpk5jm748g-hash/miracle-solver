#!/usr/bin/env python3
"""Reproducible exact algebra and finite-dimensional spectral checks for V179.

These are mathematical unit tests, NOT proof of the positive-g bulk Drude law.
"""
import json
from pathlib import Path
import sympy as sp
import fitz

P = Path(__file__).resolve().parent
p,T,force,phi,dphi=sp.symbols('p T u phi dphi', real=True)
assert T.is_real


def H(n):
    if n==0: return sp.Integer(1)
    if n==1: return p
    a,b=sp.Integer(1),p
    for k in range(2,n+1): a,b=b,sp.expand(p*b-(k-1)*T*a)
    return b

def Eg(x):
    expr=sp.Poly(sp.expand(x),p)
    ans=0
    for (d,), coeff in expr.terms():
        if d%2==0:
            ans += coeff*sp.factorial2(d-1)*T**(d//2)
    return sp.factor(ans)

checks=[]
def ck(label, predicate):
    if not bool(predicate):
        raise AssertionError(label+': '+str(predicate))
    checks.append(label)

# Orthogonality + Parseval normalization for a finite Wick basis.
for m in range(0,9):
    for n in range(0,9):
        val=sp.simplify(Eg(H(m)*H(n)) - (sp.factorial(m)*T**m if m==n else 0))
        ck(f'wick_orthogonality_{m}_{n}', val==0)

# Weak tests for all even ranks through 10, checking exact lower/higher coefficients.
for n in range(0,11,2):
    ltest=sp.expand(dphi*p*H(n)-phi*force*sp.diff(H(n),p))
    upper=sp.simplify(Eg(ltest*H(n+1))/sp.factorial(n+1))
    ck(f'weak_test_upper_rank_{n}', sp.simplify(upper-T**(n+1)*dphi)==0)
    if n>=2:
        lower=sp.simplify(Eg(ltest*H(n-1))/sp.factorial(n-1))
        ck(f'weak_test_lower_rank_{n}', sp.simplify(lower-n*T**(n-1)*(T*dphi-force*phi))==0)
    for other in [x for x in range(0,12) if x%2==1 and x not in (n-1,n+1)]:
        coeff=sp.simplify(Eg(ltest*H(other))/sp.factorial(other))
        ck(f'weak_test_no_other_rank_{n}_{other}', coeff==0)

# Direct momentum-Hermite rank transitions, for an actual form of quartic force.
q,nu,g=sp.symbols('q nu g',real=True)
for n in (0,2,4,6):
    psi=q**2*H(n)
    Lpsi=sp.expand(p*sp.diff(psi,q) -(nu*q+g*q**3)*sp.diff(psi,p))
    for m in range(0,10):
        if (m%2)!=1: continue
        a=sp.factor(Eg(Lpsi*H(m))/sp.factorial(m)/T**m)
        ck(f'liouville_block_rank_{n}_{m}', (a==0) if m not in (n-1,n+1) else True)

# Finite REAL skew Hamiltonian toy: verifies the exact Gram-regulator identity.
L=sp.Matrix([[0,-1,0,0,0],[1,0,0,0,0],[0,0,0,-2,0],[0,0,2,0,0],[0,0,0,0,0]])
j=sp.Matrix([1,2,3,4,5]); mass=(j.T*j)[0]
assert mass==55
order=[0,2,1,3,4]
for r in (sp.Rational(1,2), sp.Integer(1), sp.Integer(2)):
    target=sp.factor((j.T*(r*r*(r*r*sp.eye(5)-L*L).inv())*j)[0])
    previous=mass
    for M in range(1,6):
        A=sp.eye(5)[:,order[:M]]
        Gram=A.T*(-L*L+r*r*sp.eye(5))*A
        v=A.T*(-L)*j
        qM=sp.factor(mass-(v.T*Gram.inv()*v)[0])
        ck(f'gram_upper_r{r}_M{M}', sp.simplify(qM-target)>=0)
        ck(f'gram_monotone_r{r}_M{M}', sp.simplify(previous-qM)>=0)
        previous=qM
    ck(f'gram_equals_regulator_r{r}', sp.simplify(previous-target)==0)

# Spectral-window factor 2 is sharp at |omega|=r.
r=sp.symbols('r',positive=True)
ck('closed_window_weight_one_half', sp.simplify(r*r/(r*r+r*r)-sp.Rational(1,2))==0)

# Record V178 vs V179 body survival (PDF page count and text only).
old=P/'DIRECT_HAMILTONIAN_THERMAL_V178_INTEGRATED_20261106.pdf'
new=P/'DIRECT_HAMILTONIAN_THERMAL_V179_INTEGRATED_20261107.pdf'
if old.exists() and new.exists():
    with fitz.open(old) as a, fitz.open(new) as b:
        ck('cumulative_page_count_nondecrease',len(b)>=len(a))
        ck('all_previous_body_pages_exact_text',all(a[i].get_text()==b[i].get_text() for i in range(1,len(a))))
        counts={'v178_pages':len(a),'v179_pages':len(b),'previous_body_pages_identical':len(a)-1}
else:
    counts={}

out={'version':'V179','date_kst':'2026-11-07','pass_count':len(checks),'all_pass':True,
     'pass_labels':checks,'page_preservation':counts,
     'interpretation':'Exact Wick algebra, rank sparsity, finite spectral Gram algebra and PDF preservation only. NO proof of actual infinite-volume D_g=0 or DC conductivity.'}
(P/'V179_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print('PASS',len(checks),'exact algebra / Gram / PDF-preservation checks')
print(counts)
