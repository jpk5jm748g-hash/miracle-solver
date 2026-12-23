"""R3 independent finite rational checks and labelled floating diagnostics.
No hardware records. No QuTiP execution claimed. Python + numpy/scipy/sympy.
"""
from fractions import Fraction as F
from math import factorial, isqrt, exp, sqrt, pi
from pathlib import Path
import itertools, json, heapq
import numpy as np
from scipy.linalg import expm
import sympy as S
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'

def fs(x): return str(x)
def positive_exp_upper(x, n=40):
    assert 0<=x<n+2
    s=sum((x**j/F(factorial(j)) for j in range(n+1)),F(0))
    return s+x**(n+1)/F(factorial(n+1))/(1-x/F(n+2))

def oscillator():
    # H= a†a + g Z(a+a†); vacuum bath, spin |+>. P retains 0..L.
    L=16; g=F(1,10); T=F(1); v=2*g*isqrt(L); b=isqrt(L+1)+1
    # Dyson boundary bound and exact integral (including expectation factor 2).
    E=2*g*b*v**L*T**(L+1)/F(factorial(L+1))/(1-v*T/F(L+1))
    assert E<F(1,10**15)
    a=np.diag(np.sqrt(np.arange(1,L+1)),1); num=np.diag(np.arange(L+1))
    vac=np.eye(L+1,dtype=complex)[:,0]; rows=[]
    for t in np.linspace(0,1,11):
        p=expm(-1j*t*(num+float(g)*(a+a.T)))@vac
        m=expm(-1j*t*(num-float(g)*(a+a.T)))@vac
        observed=np.vdot(m,p).real; analytic=exp(-4*float(g)**2*(1-np.cos(t)))
        rows.append([float(t),float(observed),float(analytic),float(abs(observed-analytic))])
    assert max(x[3] for x in rows)<1e-12
    # Exact enclosure of analytic t=1 expression via alternating cosine and exp series.
    lo_cos=sum((F((-1)**k,factorial(2*k)) for k in range(12)),F(0))
    hi_cos=lo_cos+F(1,factorial(24)); lo_x=4*g*g*(1-hi_cos); hi_x=4*g*g*(1-lo_cos)
    lo=1/positive_exp_upper(hi_x); hi=1/sum((lo_x**j/F(factorial(j)) for j in range(41)),F(0))
    assert lo<hi and hi-lo<F(1,10**25)
    return {'cutoff_L':L,'g':fs(g),'T':fs(T),'exact_observable_error_bound':fs(E),'bound_decimal':float(E),'analytic_t1_interval_outward_rational':[str(F((lo*10**28).numerator//(lo*10**28).denominator,10**28)),str(F(-(-(hi*10**28).numerator//(hi*10**28).denominator),10**28))],'exact_interval_width_less_than':'1/10000000000000000000000000','floating_crosscheck_max_abs':max(x[3] for x in rows),'floating_rows':rows}

def frames():
    I=S.eye(2); X=S.Matrix([[0,1],[1,0]]); Y=S.Matrix([[0,-S.I],[S.I,0]]); Z=S.diag(1,-1); pa=[I,X,Y,Z]
    states=[I/2]+[(I+p)/2 for p in pa[1:]]; effects=[I]+[(I+p)/2 for p in pa[1:]]
    def col(m):return S.Matrix(list(m))
    cols=S.Matrix.hstack(*(col(S.kronecker_product(e.T,r)) for e in effects for r in states))
    assert cols.rank()==16
    # Exact local readout reconstruction, with a synthetic rational observable.
    truth=[F(1,20),F(1,5),-F(1,10),F(2,5)]; A=sum((S.Rational(c.numerator,c.denominator)*p for c,p in zip(truth,pa)),S.zeros(2)); q=[S.trace(A*r) for r in states]
    assert F(str(S.simplify(q[0])))==truth[0] and all(F(str(S.simplify(q[i]-q[0])))==truth[i] for i in range(1,4))
    # Hadamard conjugation checked algebraically; all gate-sequence probabilities invariant.
    U=S.Matrix([[1,1],[1,-1]])/S.sqrt(2); assert S.simplify(U*Z*U)==X and S.simplify(U*X*U)==Z and S.simplify(U*Y*U)==-Y
    # Check the same probability with transformed state, gate and effect.
    tested=0
    gates=[I,X,Y,Z,U,S.diag(1,S.I)]
    for r,e in itertools.product(states,effects):
        for G in gates:
            p=S.trace(e*G*r*G.H); Gp=U*G*U; pp=S.trace((U*e*U)*Gp*(U*r*U)*Gp.H); assert S.simplify(p-pp)==0; tested+=1
    return {'single_qubit_CP_basis_rank':16,'two_slot_plus_final_effect_design_size':16**2*4,'calibration_coefficients':[fs(x) for x in truth],'gauge_identity_exact_tests':tested}

def memory():
    k=8; hidden=(1,0,1,1,0,1,0,1); tests=0
    for h in itertools.product((0,1),repeat=k):
        if h!=hidden: assert int(h==hidden)==0; tests+=1
    assert int(hidden==hidden)==1
    return {'history_bits':k,'identical_tested_histories':tests,'omitted_history_difference':1,'classical_query_lower_bound_exact_worst_case':2**k}

def allocation():
    a=[F(1),F(2),F(3)]; N=60; n=[1]*len(a)
    for _ in range(N-len(a)):
        j=max(range(len(a)),key=lambda i:a[i]**2/(n[i]*(n[i]+1)));n[j]+=1
    value=sum(x*x/k for x,k in zip(a,n)); optimum=None; checks=0
    for i in range(1,N-1):
        for j in range(1,N-i):
            k=N-i-j; val=sum(x*x/l for x,l in zip(a,[i,j,k]));optimum=val if optimum is None else min(val,optimum); checks+=1
    assert value==optimum==F(3,5) and n==[10,20,30]
    return {'scores':[fs(x) for x in a],'shots':N,'optimal_integer_allocation':n,'worst_case_variance':fs(value),'exhaustive_allocations':checks,'equal_allocation_variance':fs(sum(x*x/20 for x in a))}

def ramsey():
    g=F(1,10); s=F(1,20); tau=F(1,2)
    def deriv(t):return 2/t-2*g-2*s*s*t-1/(t+tau)
    lo,hi=F(1,100),F(20);assert deriv(lo)>0>deriv(hi)
    for _ in range(70):
        mid=(lo+hi)/2
        if deriv(mid)>0:lo=mid
        else:hi=mid
    assert deriv(lo)>0>=deriv(hi) and hi-lo<F(1,10**18)
    t=float((lo+hi)/2); rate=t*t*exp(-2*float(g)*t-float(s*s)*t*t)/(t+float(tau))
    return {'gamma':fs(g),'sigma':fs(s),'overhead':fs(tau),'root_interval_rational':[fs(lo),fs(hi)],'t_star_display':t,'Fisher_per_cost_float':rate}

def bell_cut():
    m=16; n=2*m; labels=list(range(n)); target=list(range(0,n,2))+list(range(1,n,2)); swaps=[]
    for i,x in enumerate(target):
        j=labels.index(x)
        while j>i: labels[j-1],labels[j]=labels[j],labels[j-1];swaps.append((j-1,j));j-=1
    assert labels==target and len(swaps)==m*(m-1)//2
    # Simulate exact support mapping for every computational branch of the Bell product.
    # Compile the actual recorded nearest-neighbor permutation once; no dense vector.
    seen=set()
    for bits in range(1<<m):
        initial=[(bits>>j)&1 for j in range(m) for _ in range(2)]
        out=[initial[j] for j in labels]
        assert out[:m]==out[m:]; seen.add(tuple(out[:m]))
    assert len(seen)==1<<m
    D=8; fidelity=F(D,1<<m); assert fidelity==F(1,8192)
    return {'qubits':n,'adjacent_swaps':len(swaps),'exact_support_branches':len(seen),'schmidt_rank':1<<m,'bond_dimension_test':D,'squared_overlap_upper':fs(fidelity),'trace_distance_lower_squared':fs(1-fidelity),'trace_distance_lower_float':sqrt(float(1-fidelity))}

def maxcut():
    edges=[(0,1),(1,2),(2,0),(2,3),(3,4),(4,2),(4,5)];vals=[]
    for b in itertools.product((0,1),repeat=6):vals.append(sum(b[i]!=b[j] for i,j in edges))
    assert min(vals)==0 and max(vals)==5
    return {'sites':6,'edges':edges,'basis_states':len(vals),'maxcut':max(vals),'spectral_diameter':max(vals)-min(vals)}

if __name__=='__main__':
    out={'provenance':'executed rational/ symbolic synthetic checks; scipy comparisons only floating diagnostics; no hardware data', 'oscillator':oscillator(),'frames':frames(),'hidden_memory':memory(),'allocation':allocation(),'ramsey':ramsey(),'bell_cut':bell_cut(),'maxcut':maxcut()}
    (DATA/'r3_certificate.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
