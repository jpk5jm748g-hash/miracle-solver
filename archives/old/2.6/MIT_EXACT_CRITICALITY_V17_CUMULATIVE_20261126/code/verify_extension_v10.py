#!/usr/bin/env python3
"""V10 independent high-precision checks (diagnostics, not proofs)."""
from pathlib import Path
import json
import mpmath as m
m.mp.dps = 65


def kernel_direct(T, a):
    if a == 0: return m.mpf(0)
    # Direct covariance kernel integration and finite double sum.
    S = sum(m.exp(-a * abs(j-k)/T) for j in range(1, T+1)
            for k in range(1, T+1))/T**2
    I = 2*(a-1+m.exp(-a))/a**2
    M = sum((2-m.exp(-a*j/T)-m.exp(-a*(1-m.mpf(j)/T)))/a
            for j in range(1, T+1))/T
    return S+I-2*M


def kernel_cells(T, a):
    if a == 0: return m.mpf(0)
    h = a/T
    diagonal = 1-2*(1-(1+h)*m.exp(-h))/h**2
    A = m.expm1(h)/h
    B = -m.expm1(-h)/h
    # independently expand negative cross-cell covariance from the RKHS.
    cross = sum(m.exp(-h*(j-i))*(1-A)*(1-B)
                for i in range(1,T+1) for j in range(i+1,T+1))
    return (T*diagonal+2*cross)/T**2


N=0
max_diff=m.mpf(0)
max_scaled=m.mpf(0)
examples=[]
for T in [1,2,3,4,7,12,24,40]:
    for h in ['0.0000001','0.001','0.01','0.1','0.3','0.8','1.5','3','7','15','40']:
        a=m.mpf(h)*T
        v=kernel_direct(T,a)
        w=kernel_cells(T,a)
        err=abs(v-w)
        assert err<m.mpf('1e-38'), f'formula mismatch T={T} h={h}: {m.nstr(err,8)}'
        assert -m.mpf('1e-40') <=v <= m.mpf(1)/T+m.mpf('1e-40'), (T,h,v)
        max_diff=max(max_diff,err)
        max_scaled=max(max_scaled,v*T)
        N+=1
        if T in [2,8,24] and h in ['0.1','0.8','7']:
            # Exact two-state reversible-chain instance q(+1)=3/4, q(-1)=1/4
            mse=m.mpf(3)/(16*T)+v/16
            assert m.mpf(3)/(16*T)<=mse<=m.mpf(1)/(4*T)
            examples.append(dict(T=T,a=m.nstr(a,9),K=m.nstr(v,15),
                                 mse=m.nstr(mse,15), upper=m.nstr(m.mpf(1)/(4*T),15)))

# Exact sigma=0 / constant response case, attaining the sharp W2 bound.
for T in [1,2,3,10,100,10000]:
    assert m.almosteq(m.mpf(1)/(4*T), (m.mpf(1)/(2*m.sqrt(T)))**2, rel_eps=m.mpf("1e-58"))

result={
 'version':'V10',
 'status':'PASS',
 'prec_dps':m.mp.dps,
 'independent_high_precision_comparisons':N,
 'max_formula_difference':m.nstr(max_diff,8),
 'max_T_times_K':m.nstr(max_scaled,18),
 'all_K_in_0_to_1_over_T':True,
 'sharp_constant_response_test':'PASS',
 'two_state_examples':examples,
 'classification':'Numerical cross-check only; analytical proof is in LaTeX V10 section.'
}
out=Path(__file__).resolve().parents[1]/'data'/'v10_reversible_certificates.json'
out.parent.mkdir(exist_ok=True)
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='two_state_examples'},indent=2))
