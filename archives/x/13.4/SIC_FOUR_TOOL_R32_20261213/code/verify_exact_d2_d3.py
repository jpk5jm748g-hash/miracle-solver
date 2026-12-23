#!/usr/bin/env python3
"""Exact algebraic d=2,3 SIC projectors and all Weyl-Heisenberg Gram entries.
Checks are symbolic using SymPy; no floating-point arithmetic certifies a claim.
"""
import sys, json
import sympy as S
I=S.I
sq3=S.sqrt(3)

def zero(expr):
    return S.simplify(S.expand_complex(expr))==0

def D(d,p,q,adjusted=True):
    w = S.Integer(-1) if d==2 else (-1+I*sq3)/2
    tau = -I if d==2 else (-1-I*sq3)/2
    M=S.zeros(d)
    for j in range(d): M[(j+p)%d,j]=(tau**(p*q) if adjusted else S.Integer(1))*w**(q*j)
    return M.applyfunc(S.simplify)

p2=S.Matrix([[3+sq3, sq3*(1-I)],[sq3*(1+I), 3-sq3]])/6
p3=S.Matrix([[0,0,0],[0,1,-1],[0,-1,1]])/2
results={}
for d,P in [(2,p2),(3,p3)]:
    ops={(p,q):D(d,p,q) for p in range(d) for q in range(d)}
    keys=list(ops)
    overlap={key:S.trace(P*ops[key]) for key in keys}
    Gram=S.Matrix(d*d,d*d,lambda a,b:S.trace(P*ops[keys[a]].conjugate().T*ops[keys[b]]))
    twirl=sum((Dg*P*Dg.conjugate().T for Dg in ops.values()),S.zeros(d))
    w = S.Integer(-1) if d==2 else (-1+I*sq3)/2
    bvals={key:S.trace(D(d,*key,adjusted=False).conjugate().T*P) for key in keys}
    checks={
        'projector_Hermitian':all(zero((P-P.conjugate().T)[i,j]) for i in range(d) for j in range(d)),
        'projector_idempotent':all(zero((P*P-P)[i,j]) for i in range(d) for j in range(d)),
        'projector_trace_one':zero(S.trace(P)-1),
        'overlap_nonidentity_norm_sq':all(zero(overlap[k]*S.conjugate(overlap[k])-S.Rational(1,d+1)) for k in keys if k!=(0,0)),
        'Gram_diagonal_one':all(zero(Gram[i,i]-1) for i in range(d*d)),
        'Gram_pairwise_norm_sq':all(zero(Gram[i,j]*S.conjugate(Gram[i,j])-S.Rational(1,d+1)) for i in range(d*d) for j in range(d*d) if i!=j),
        'Gram_quadratic':all(zero((Gram*Gram-d*Gram)[i,j]) for i in range(d*d) for j in range(d*d)),
        'Gram_trace':zero(S.trace(Gram)-d*d),
        'POVM_twirl':all(zero((twirl-d*S.eye(d))[i,j]) for i in range(d) for j in range(d)),
        'phase_Hermitian_relation':all(zero(bvals[(-p)%d,(-q)%d]-w**(p*q)*S.conjugate(bvals[p,q])) for p in range(d) for q in range(d)),
        'phase_twisted_convolution':all(zero(sum((bvals[a]*bvals[((g[0]-a[0])%d,(g[1]-a[1])%d)]*w**(a[1]*((g[0]-a[0])%d)) for a in keys),S.Integer(0))-d*bvals[g]) for g in keys),
    }
    if not all(checks.values()): raise AssertionError((d,checks))
    results[str(d)]={'dimension':d,'field':'Q(sqrt(3),i)' if d==2 else 'Q(sqrt(3),i)',
       'projector':str(P),'checks':checks,'Gram_size':[d*d,d*d], 'rank_from_quadratic_and_trace':d,
       'positive_semidefinite':'Hermitian projector implies every Gram = V*V'}
    print('d=%s EXACT CLOSED: %s symbolic checks, Gram rank=%d'%(d,len(checks),d))
if len(sys.argv)>1:
    with open(sys.argv[1],'w') as f: json.dump(results,f,indent=2)
