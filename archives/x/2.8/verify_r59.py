#!/usr/bin/env python3
"""R59 exact-rational certification of local Gaussian effects and coupled QG transfer."""
import json, math, itertools
from fractions import Fraction as Q
from pathlib import Path
import sympy as sp
from r58_compile import convert

BASE = Path(__file__).resolve().parent
P=sp.diag(0,1); X=sp.Matrix([[0,1],[1,0]]); I=sp.eye(2)
R=Q(1,4); sigma=R; delta=Q(1,32); eta=Q(1,8192)
# q=m+1=15 is the conservative universal Taylor choice at R=1/4, eta=1/8192.
q=15; m=q-1
s=sum(((-R)**j/Q(math.factorial(j)) for j in range(m+1)),Q(0))
f=1-s
rem=R**q/Q(math.factorial(q))
assert rem<eta
f_m=sp.Rational(f.numerator,f.denominator)
I4=sp.eye(4); P1=sp.kronecker_product(P,I); X1=sp.kronecker_product(X,I); P2=sp.kronecker_product(I,P)
g1=sp.Rational(1,8)*I+f_m*P/2+X/64
g2=sp.Rational(1,8)*I4+f_m*P1/2-X1/64+P2/16
assert g1==g1.T and g2==g2.T
assert (sp.kronecker_product(g1,I)*g2-g2*sp.kronecker_product(g1,I))!=sp.zeros(4)

def enc_mat(A):
    return [[str(sp.Rational(A[i,j])) for j in range(A.cols)] for i in range(A.rows)]
spec={
 'N':2,'delta':str(delta),'weight_l1_error_bound':'0',
 'matrix_norm_error_bound':str(eta),
 'effects':[{'weight_rational':'1/2','support':[0],'matrix':enc_mat(g1)},
            {'weight_rational':'1/2','support':[0,1],'matrix':enc_mat(g2)}]
}
(BASE/'R59_GAUSSIAN_INPUT.json').write_text(json.dumps(spec,indent=2)+'\n')
out=convert(spec)
assert out['M']==128 and out['support_count_h']==2 and out['floor_counts']==[64,64] and out['zero_slot_count_R']==0
(BASE/'R59_GAUSSIAN_OUTPUT.json').write_text(json.dumps(out,indent=2)+'\n')

def parse_mat(rows):
    return sp.Matrix([[sp.Rational(val) if not isinstance(val,list) else sp.Rational(val[0]) for val in row] for row in rows])

def is_psd(M):
    assert M == M.T
    for size in range(1,M.rows+1):
        for inds in itertools.combinations(range(M.rows),size):
            assert M.extract(inds,inds).det()>=0

K=sp.zeros(4)
for eff in out['effects']:
    A=parse_mat(eff['matrix'])
    if eff['support']==[0]:
        A=sp.kronecker_product(A,I)
    assert A.rows==4
    is_psd(A);is_psd(I4-A)
    K+=eff['multiplicity']*A/out['M']
assert K==K.T
assert K[0,1]==K[0,2]==K[0,3]==K[1,2]==K[1,3]==K[2,3]==0
is_psd(K)
# Certified lower Gaussian enclosure f_exact in [f_m-rem,f_m+rem].
coefficient_identity=K[0,0]
coefficient_P1=K[2,2]-K[0,0]
coefficient_P2=K[1,1]-K[0,0]
assert K[3,3]==coefficient_identity+coefficient_P1+coefficient_P2
# QG3 residual minimal lower value, physical P1=1 or 0 and P2=0.
qg3=min(coefficient_identity-sp.Rational(3,32),
        coefficient_identity+coefficient_P1-sp.Rational(3,32)-(f_m+sp.Rational(rem.numerator,rem.denominator))/2)
# QG4 encoded V|x>=|x,0>: x=0,1; f_lower for x=1.
qg4=min(sp.Rational(5,32)-coefficient_identity,
        sp.Rational(5,32)+(f_m-sp.Rational(rem.numerator,rem.denominator))/2-coefficient_identity-coefficient_P1)
assert qg3>sp.Rational(203,10240)
assert qg4>0
# Ensure the constant commutator's scalar coefficient survives rationalization.
e1,e2=out['effects']; E1=parse_mat(e1['matrix']); E2=parse_mat(e2['matrix'])
comm=sp.kronecker_product(E1,I)*E2-E2*sp.kronecker_product(E1,I)
assert comm!=sp.zeros(4)
assert abs(f_m-sp.Rational(1,4))<sp.Rational(1,10) # basic independent consistency control
# Exact remainder bound is much stronger than the declared input contract.
result={
 'version':'R59','status':'PASS', 'q':q,'m':m,'sigma':'1/4', 'L':'1',
 'actual_taylor_error_bound':str(rem), 'contract_eta':str(eta),
 'gaussian_coefficient_taylor':str(f_m),
 'output_M':out['M'],'output_counts':out['floor_counts'],
 'r58_universal_guarantee':str(sp.Rational(203,10240)),
 'direct_qg3_lower':str(qg3),'direct_qg4_slack_lower':str(qg4),
 'noncommuting':True,'local_positive_contractions_verified':True,
 'initial_global_qg3_margin':'1/32','initial_encoded_qg4_slack':'1/32',
 'universal_QMA_hard_compiler':'NOT_CLOSED'
}
(BASE/'R59_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
print('R59 PASS, M=',out['M'],' q=',q)
print('f_m=',f_m, 'Taylor <=',rem)
print('direct QG3 lower=',qg3, 'decimal=',float(qg3))
print('direct QG4 lower=',qg4, 'decimal=',float(qg4))
