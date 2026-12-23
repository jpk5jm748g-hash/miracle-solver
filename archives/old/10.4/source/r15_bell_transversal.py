#!/usr/bin/env python3
"""R15 exact [[5,1,3]] transversal logical Bell measurement certificate.
Pure Python standard-library exhaustive arithmetic; no inaccessible hardware inputs.
Authors: Mr.K (research draft); results refer to explicit conditional error models.
"""
import json, csv, math, itertools, pathlib
from fractions import Fraction

BASE = pathlib.Path(__file__).resolve().parent
STABILIZERS=('XZZXI','IXZZX','XIXZZ','ZXIXZ')
N=5

def syndrome(bits):
    """Bell pair 2-bit symbols e_i: 1=flip XX, 2=flip ZZ, 3=both."""
    assert len(bits)==N
    out=[]
    for g in STABILIZERS:
        s=0
        for e, op in zip(bits, g):
            if op=='X': s^=bool(e & 1)
            elif op=='Z': s^=bool(e & 2)
            elif op=='Y': s^=bool(e & 1) ^ bool(e & 2)
        out.append(int(s))
    return tuple(out)

def logical(bits):
    return (sum(bool(x&1) for x in bits)%2, sum(bool(x&2) for x in bits)%2)

def xor_symbol(a,b): return a^b

def gf2_solve(columns, rhs):
    """Unique GF(2) solver for m=2u erased Bell outcome bits, 4 constraints."""
    m=len(columns)
    solutions=[]
    for mask in range(1<<m):
        s=[0]*4
        for j,col in enumerate(columns):
            if (mask>>j)&1:
                for k in range(4):s[k]^=col[k]
        if tuple(s)==tuple(rhs): solutions.append(mask)
    if len(solutions)!=1: return None
    return solutions[0]

COL=[]
for i in range(N):
    rowcols=[]
    for b in (1,2):
        patt=[0]*N;patt[i]=b
        rowcols.append(syndrome(patt))
    COL.append(tuple(rowcols))

SINGLE={}
for i in range(N):
    for e in (1,2,3):
        pat=[0]*N;pat[i]=e;s=syndrome(pat)
        assert s != (0,0,0,0) and s not in SINGLE
        SINGLE[s]=(i,e)
assert len(SINGLE)==15

def decode_flips(observed):
    """Use stabilizer parity on noisy, but non-erased Bell outcome symbols."""
    err=list(observed)
    s=syndrome(err)
    if s in SINGLE:
        i,e=SINGLE[s];err[i]^=e
    return logical(err)

def recover_with_erasures(noisy):
    """noisy has symbols 0,1,2,3 or None for erased complete physical Bell pair."""
    missing=[i for i,x in enumerate(noisy) if x is None]
    if len(missing)>2: return None
    if not missing: return decode_flips(noisy)
    known=[0 if x is None else x for x in noisy]
    rhs=syndrome(known)
    cols=[COL[i][b] for i in missing for b in range(2)]
    sol=gf2_solve(cols,rhs)
    if sol is None: return None
    for t,i in enumerate(missing):
        known[i]=((sol>>(2*t))&1)|(((sol>>(2*t+1))&1)<<1)
    assert syndrome(known)==(0,0,0,0)
    return logical(known)

counts={w:[0]*4 for w in range(6)}
for pat in itertools.product(range(4),repeat=5):
    weight=sum(x!=0 for x in pat)
    out=decode_flips(pat)
    idx=2*out[0]+out[1]
    counts[weight][idx]+=1
assert counts == {0:[1,0,0,0],1:[15,0,0,0],2:[0,30,30,30],
                  3:[60,70,70,70],4:[135,90,90,90],5:[45,66,66,66]},counts
assert sum(map(sum,counts.values()))==1024

# Prove all 64 ideally permitted physical Bell records, and all single-site
# classical flips and all one/two entire erased Bell-pair records.
legal=[p for p in itertools.product(range(4),repeat=N) if syndrome(p)==(0,)*4]
assert len(legal)==64
nchecks=0
for ideal in legal:
    goal=logical(ideal)
    assert decode_flips(ideal)==goal;nchecks+=1
    for i in range(N):
        for e in (1,2,3):
            noisy=list(ideal);noisy[i]^=e
            assert decode_flips(noisy)==goal
            nchecks+=1
    for u in (1,2):
        for missing in itertools.combinations(range(N),u):
            obsc=list(ideal)
            for i in missing:obsc[i]=None
            assert recover_with_erasures(obsc)==goal
            nchecks+=1
assert nchecks==64*(1+15+5+10)==1984

# The logical class histogram stays uniform in its three nonidentity symbols.
fail_by_weight={w:sum(counts[w][1:]) for w in range(6)}
assert fail_by_weight == {0:0,1:0,2:90,3:210,4:270,5:198}

def exact_failure(p):
    if not (0<=p<=1):raise ValueError('p must be probability')
    return sum(fail_by_weight[w]*(p/3)**w*(1-p)**(5-w) for w in range(2,6))

def erasure_failure(e):
    return 10*e**3-15*e**4+6*e**5

def refined_pair_error_bound(u,variance,covariance):
    """Gaussian correlated phases, independent randomized dephasing, gate flags."""
    # u may be a per-pair gate-event probability (independent across pairs)
    mu=-math.expm1(-variance/2)/2
    mpair=(1-2*math.exp(-variance/2)+math.exp(-variance)*math.cosh(covariance))/4
    joint=u*u+2*u*(1-u)*mu+(1-u)**2*mpair
    return {'phase_one':mu,'phase_pair':mpair,'joint_error_per_pair':joint,
            'bell_union_failure':10*joint}

# Exact symbolic polynomial and threshold algebra (not just floating samples).
try:
    import sympy as _sp
    _p = _sp.symbols('p')
    _f = 10*_p**2*(1-_p)**3 + _sp.Rational(70,9)*_p**3*(1-_p)**2 \
         + _sp.Rational(10,3)*_p**4*(1-_p) + _sp.Rational(22,27)*_p**5
    _factor = -_p*(2*_p-3)*(4*_p-3)*(16*_p**2-24*_p+3)/27
    assert _sp.simplify(_f-_p-_factor)==0
    assert _sp.simplify(_sp.diff(_f,_p)+20*_p*(2*_p-3)*(4*_p-3)**2/27)==0
except ImportError:
    pass  # finite-integer certificate and sampled identities still run.

# Native physical two-qubit Bell analyzer identities: H_A CX_{A->B}.
# This is exact 4 x 4 matrix algebra, independent of error-model statistics.
import numpy as np
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Z=np.diag([1,-1]).astype(complex)
Had=np.array([[1,1],[1,-1]],dtype=complex)/math.sqrt(2)
CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],dtype=complex)
U=np.kron(Had,I)@CNOT
assert np.allclose(U.conj().T@np.kron(Z,I)@U,np.kron(X,X),atol=1e-14)
assert np.allclose(U.conj().T@np.kron(I,Z)@U,np.kron(Z,Z),atol=1e-14)

# Symbolic exact fixed point: f(q)-q = -q(2q-3)(4q-3)(16q^2-24q+3)/27.
threshold=(3-math.sqrt(6))/4
for p in [0, 1e-6, 1e-4, 1e-3, .01, .05, .1, .13, threshold, .2, .75,1.0]:
    f=exact_failure(p)
    factor=-p*(2*p-3)*(4*p-3)*(16*p*p-24*p+3)/27
    assert abs(f-p-factor)<4e-14,(p,f,p+factor)
assert exact_failure(.1)<.1 and exact_failure(.14)>.14

# 20 actual fault locations: one CNOT, one H, two detector bits per physical pair.
per_operation_r=1e-4
p_site=1-(1-per_operation_r)**4
lengths=[200,1000,10000,1000000]
rows=[]
for km in lengths:
    nseg=math.ceil(km/25); swaps=nseg-1
    error_budget=5e-4
    p=p_site;level=0
    while swaps*p>error_budget:
        p=exact_failure(p);level+=1
        assert level<10
    rows.append({'km':km,'elementary_segments':nseg,'swaps':swaps,'concat_level':level,
                 'physical_pairs_per_logical_swap':5**level,
                 'ops_per_logical_swap':4*5**level,
                 'pair_site_fault_probability':p_site,
                 'logical_swap_fault_probability':p,
                 'network_union_Bell_fault':swaps*p})

# Exact theorem for arbitrary correlations: event "two pair sites bad" is
# bounded by the sum of measured pairwise joint fault probabilities.
# Here an example with Gaussian cross-pair correlation and independently faulty gates.
example={'gate_fault_per_physical_location':1e-4,'gaussian_phase_variance_rad2':1e-4,
         'gaussian_phase_correlation_rho':0.5}
u=1-(1-example['gate_fault_per_physical_location'])**4
example.update(refined_pair_error_bound(u,example['gaussian_phase_variance_rad2'],
                                        example['gaussian_phase_variance_rad2']*example['gaussian_phase_correlation_rho']))
example['phased_single_site_fault_probability']=u+(1-u)*example['phase_one']

# Further exact GF2 certificate: each 2-site erasure matrix has full rank four.
def rank(cols):
    vecs=[sum(int(col[k])<<k for k in range(4)) for col in cols]
    basis={}
    for v in vecs:
        for b in reversed(range(4)):
            if not ((v>>b)&1):continue
            if b in basis: v^=basis[b]
            else: basis[b]=v;break
    return len(basis)
for i,j in itertools.combinations(range(N),2):
    assert rank([*COL[i],*COL[j]])==4

res={'theorems':{'single_pair_pauli_fault_corrected':True,
 'known_erasure_pairs_corrected':2,
 'all_1024_pauli_fault_patterns_counted':True,
 'symmetric_depolarizing_logical_threshold_exact':'(3-sqrt(6))/4',
 'threshold_numerical':threshold,
 'exact_polynomial':'10p^2(1-p)^3+(70/9)p^3(1-p)^2+(10/3)p^4(1-p)+(22/27)p^5',
 'stabilizers':STABILIZERS,'H_columns':COL,'weight_logic_counts':counts,
 'exhaustive_ideal_inputs':len(legal),'checked_cases':nchecks,
 'pairwise_correlated_noise_bound':'P_fail <= sum_{i<j} P(F_i AND F_j)',
 'erasures_errors_union':'P_fail<=sum_ij P(Fi Fj)+sum_i!=j P(Fi Ej)+sum_i<j<k P(Ei Ej Ek)'},
 'synthetic_repeater_model':{'km_table':rows,'per_operation_r':per_operation_r,'segment_km':25,
 'Bell_fault_budget':5e-4,'site_fault_from_independent_operations':p_site},
 'correlated_Gaussian_phase_example':example,
 'scope':'Ideal encoded inputs, transversal no-cross-talk Bell interactions, exact classical decoding; no measured ion gates or device certification.'}
(BASE/'r15_results.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
with (BASE/'r15_distance_table.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('PASS: 1024 complete error patterns,',nchecks,'ideal-record fault/erasure checks, 10 two-site GF2 rank checks')
print('threshold exact (3-sqrt(6))/4 =',threshold)
print('counts',counts)
for row in rows:print(row)
print('correlated phase',example)
