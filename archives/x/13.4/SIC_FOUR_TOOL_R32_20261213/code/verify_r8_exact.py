#!/usr/bin/env python3
"""R8 exact finite audit: Haar fourth-moment combinatorics, projective
2-design defect identity, and exhaustive phase grids for d=2 and d=3.
No floating-point tolerance is involved in any PASS decision.
Universal all-d theorems are proved in Main.tex and Supplementary.tex.
"""
import itertools
import json
import hashlib
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
OMEGA=(-1+sp.sqrt(3)*sp.I)/2

# All 24 S_4 permutations: nonvanishing trace products for
# (U,U^*,U,U^*) with Tr U = 0, Tr U^2 either 0 or a phase times d.
weights=(1,-1,1,-1)
permutation_classes=Counter()
for perm in itertools.permutations(range(4)):
    seen=set(); val=[]
    for i in range(4):
        if i in seen: continue
        j=i; cycle=[]
        while j not in seen:
            seen.add(j); cycle.append(j); j=perm[j]
        val.append(sum(weights[z] for z in cycle))
    permutation_classes[tuple(sorted(val))]+=1
nonzero={k:v for k,v in permutation_classes.items() if not any(abs(x)==1 for x in k)}
assert nonzero=={(0,):6, (0,0):2, (-2,2):1},nonzero
assert sum(permutation_classes.values())==24
D=sp.symbols('d',integer=True,positive=True)
base=sp.factor((2*D**2+6*D)/(D*(D+1)*(D+2)*(D+3)))
assert sp.simplify(base-2/((D+1)*(D+2)))==0
variance=sp.factor(base-1/(D+1)**2)
assert sp.simplify(variance-D/((D+1)**2*(D+2)))==0
Eodd=sp.factor((D**2-1)*variance)
Eeven=sp.factor(Eodd+3*D/((D+1)*(D+2)*(D+3)))
assert sp.simplify(Eodd-D*(D-1)/((D+1)*(D+2)))==0
assert sp.simplify(Eeven-D**2/((D+1)*(D+3)))==0

# Direct d=2,3 projective 2-design / variance verification by exact matrices.
def xz(d):
    w=-1 if d==2 else OMEGA
    X=sp.zeros(d)
    for j in range(d): X[(j+1)%d,j]=1
    Z=sp.diag(*[sp.expand(w**j) for j in range(d)])
    return {(p,q):(X**p*Z**q).applyfunc(sp.simplify) for p in range(d) for q in range(d)}

def iszero(M):
    return all(sp.simplify(v)==0 for v in M)

def variance_design(P):
    d=P.rows
    assert iszero(P**2-P) and sp.trace(P)==1
    ops=xz(d)
    projections=[(U*P*U.conjugate().T).applyfunc(sp.simplify) for U in ops.values()]
    T=sum((sp.kronecker_product(Q,Q) for Q in projections),sp.zeros(d*d))/(d*d)
    swap=sp.zeros(d*d)
    for i in range(d):
        for j in range(d): swap[i*d+j,j*d+i]=1
    target=(sp.eye(d*d)+swap)/(d*(d+1))
    diff=(T-target).applyfunc(sp.simplify)
    squared=sp.simplify(sp.trace(diff*diff))
    V=sp.Integer(0)
    for g,U in ops.items():
        if g==(0,0): continue
        c=sp.simplify(sp.trace(P*U))
        V+=sp.simplify((c*sp.conjugate(c)-sp.Rational(1,d+1))**2)
    V=sp.simplify(V)
    assert sp.simplify(squared-V/d**2)==0
    return {'dimension':d,'V':str(V),'design_defect_F_squared':str(squared)}

P2=sp.Matrix([[3+sp.sqrt(3),sp.sqrt(3)*(1-sp.I)],[sp.sqrt(3)*(1+sp.I),3-sp.sqrt(3)]])/6
P3=sp.Matrix([[0,0,0],[0,sp.Rational(1,2),-sp.Rational(1,2)],[0,-sp.Rational(1,2),sp.Rational(1,2)]])
P0=sp.diag(1,0,0)
results_design=[variance_design(P2),variance_design(P3),variance_design(P0)]
assert results_design[0]['V']=='0' and results_design[1]['V']=='0'
assert results_design[2]['V']=='3/2' and results_design[2]['design_defect_F_squared']=='1/6'

# Cyclotomic arithmetic in Z[omega], omega^2+omega+1=0.
# A tuple (a,b) denotes the exact algebraic integer a+b*omega.
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
    a,b=x; c,d=y
    return (a*c-b*d,a*d+b*c-b*d)
def conj(x): a,b=x; return (a-b,-b)
def power(x,n):
    result=(1,0)
    for _ in range(n): result=mul(result,x)
    return result

def omega_power(n): return [(1,0),(0,1),(-1,-1)][n%3]
roots={2: (-1,0),3:(0,1),6:(1,1)}
labels=[(p,q) for p in range(3) for q in range(3) if (p,q)!=(0,0)]
reps=[];seen=set()
for p,q in labels:
    if (p,q) in seen:continue
    neg=((-p)%3,(-q)%3)
    reps.append((p,q));seen.update([(p,q),neg])
assert len(reps)==4

terms=[]
for p,q in labels:
    for r,s in labels:
        t,v=((-p-r)%3,(-q-s)%3)
        if (t,v)==(0,0):continue
        terms.append(((p,q),(r,s),(t,v),omega_power(q*r+(q+s)*t)))
assert len(terms)==56 # for each of 8 labels, 7 possible second labels

def skeleton(ks,N):
    unit=roots[N]
    u={}
    for g,k in zip(reps,ks):
        p,q=g
        z=power(unit,k)
        u[g]=z
        u[((-p)%3,(-q)%3)]=mul(omega_power(p*q),conj(z))
    assert len(u)==8
    for (p,q),z in u.items():
        assert u[((-p)%3,(-q)%3)]==mul(omega_power(p*q),conj(z))
        assert mul(z,conj(z))==(1,0)
    return u

def trace_cube(u):
    total=(0,0)
    for g,h,k,omega in terms:
        total=add(total,mul(mul(mul(u[g],u[h]),u[k]),omega))
    result=(3*total[0],3*total[1])
    assert result[1]==0,result
    return result[0]

grid_results=[]
for N in (2,3,6):
    values=[]; maxval=-10**12; best=None;count=0
    for ks in itertools.product(range(N),repeat=4):
        score=trace_cube(skeleton(ks,N))
        values.append(score)
        if score>maxval: maxval,best,count=score,ks,1
        elif score==maxval:count+=1
    assert maxval<=48
    grid_results.append({'d':3,'N':N,'grid_size':N**4,
                         'max_trace_A_cubed':maxval,
                         'min_Delta':str(Fraction(48-maxval,216)),
                         'maximizer_count':count,'witness_phase_indices':list(best),
                         'trace_cubes_SHA256':hashlib.sha256(','.join(str(x) for x in values).encode()).hexdigest()})
assert grid_results[-1]['max_trace_A_cubed']==48
# Exact algebraic check that a full N=6 maximizer reconstructs a pure state.
ks=grid_results[-1]['witness_phase_indices']; u=skeleton(ks,6)
ops=xz(3)
A=sp.zeros(3)
for g,z in u.items():
    A+=(sp.Integer(z[0])+sp.Integer(z[1])*OMEGA)*ops[g]
A=A.applyfunc(sp.simplify)
B=(sp.eye(3)+A/2)/3
assert iszero(B*B-B)
assert iszero(B-B.conjugate().T)
assert sp.trace(B)==1

# The even-d=2 phase manifold consists only of three binary signs.
X=sp.Matrix([[0,1],[1,0]])
Z=sp.diag(1,-1)
for sx,sz,sy in itertools.product((-1,1),repeat=3):
    A=sx*X+sz*Z+sy*sp.I*(X*Z)
    assert iszero(A**2-3*sp.eye(2))
    B=(sp.eye(2)+A/sp.sqrt(3))/2
    assert iszero(B*B-B)
    assert sp.trace(B)==1

certificate={
 'version':'R8', 'status':'PASS','exact_arithmetic':True,
 'Haar_S4_nonzero_cycle_classes':{str(k):v for k,v in nonzero.items()},
 'Haar_mean_odd':'d*(d-1)/((d+1)*(d+2))',
 'Haar_mean_even':'d**2/((d+1)*(d+3))',
 'Haar_values':{str(k):str((k*(k-1)/((k+1)*(k+2))) if k%2 else (k*k/((k+1)*(k+3)))) for k in []},
 'design_identity_exact_tests':results_design,
 'd2_self_inverse_sign_components_tested':8,
 'd3_phase_grid_exact':grid_results,
 'all_d_claim_proof':'Main.tex and Supplementary.tex; not inferred from finite tests',
 'universal_rank_one_SIC_existence':'NOT CLOSED'
}
for k in (2,3,4,5,6,8):
    val=Fraction(k*(k-1),(k+1)*(k+2)) if k%2 else Fraction(k*k,(k+1)*(k+3))
    certificate['Haar_values'][str(k)]=str(val)
output=ROOT/'certificates/r8_exact.json'
output.write_text(json.dumps(certificate,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'status':'PASS','mean':certificate['Haar_values'],
                  'design_checks':results_design,'grid':grid_results},indent=2))
