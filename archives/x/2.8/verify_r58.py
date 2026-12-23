#!/usr/bin/env python3
"""R58 certified rational local-effect conversion: exact-rational reproducibility.
The general QMA->certified-mixture task is NOT solved; input PSD and
operator-norm approximation contracts are mathematical premises.
"""
from fractions import Fraction as F
import json, itertools
import sympy as sp

I2=sp.eye(2); X=sp.Matrix([[0,1],[1,0]]); Z=sp.diag(1,-1); P=sp.diag(0,1)
I4=sp.eye(4)
kron=sp.kronecker_product
Fphys=kron(P,I2)
X1=kron(X,I2); Z1=kron(Z,I2); Za=kron(I2,Z); Pa=kron(I2,P)
t=sp.Rational(1,64); s=sp.Rational(1,16)
w1=sp.Rational(7,19); w2=sp.Rational(12,19)
B1=sp.Rational(5,32)*I4+sp.Rational(1,2)*Fphys+t*X1
B2=sp.Rational(5,32)*I4+sp.Rational(1,2)*Fphys-sp.Rational(7,12)*t*X1+s*Pa
K=w1*B1+w2*B2
C_F=sp.Rational(3,32)*I4+sp.Rational(1,2)*Fphys
V=sp.Matrix([[1,0],[0,0],[0,1],[0,0]])
U_F=sp.Rational(5,32)*I2+sp.Rational(1,2)*P
D=sp.Rational(1,16)
assert K == sp.Rational(5,32)*I4+sp.Rational(1,2)*Fphys+w2*s*Pa
assert V.T*K*V==U_F
assert B1*B2!=B2*B1

def psd(A):
    assert A==A.T
    for length in range(1,A.rows+1):
        for ix in itertools.combinations(range(A.rows),length):
            assert sp.det(A.extract(ix,ix))>=0, (length,ix)
    return True
for B in [B1,B2]:
    psd(B); psd(I4-B)
psd(K-C_F-D*I4)
# Positive rational raw input weights and rational approximations of true effects
eta=sp.Rational(1,100000)
wraw=[w1+sp.Rational(1,100000), w2-sp.Rational(1,100000)]
ew=sum(abs(r-w) for r,w in zip(wraw,[w1,w2]))
assert ew==sp.Rational(1,50000) and sum(wraw)==1
Crow=[B1+eta*Z1,B2+eta*kron(X,Z)]
Bsafe=[(C+eta*I4)/(1+2*eta) for C in Crow]
for Bt in Bsafe:
    psd(Bt);psd(I4-Bt)
e=ew+2*eta/(1+2*eta)
M=64
q=[int(sp.floor(M*r)) for r in wraw]
R=M-sum(q)
assert q==[23,40] and R==1
Kdown=(q[0]*Bsafe[0]+q[1]*Bsafe[1])/M
alpha=e/(sp.Rational(5,32)+e)
Kout=(1-alpha)*Kdown
bound=sp.Rational(203,320)*D
margin=D-e-sp.Rational(R,M)-alpha
assert margin>=bound
psd(Kout-C_F-bound*I4)
psd(U_F-V.T*Kout*V)
# Split the R zero slots into nonzero existing supports, preserving the operator.
# One chosen q1 copies of D1 are replaced by q1+R copies of q1/(q1+R) D1.
S1=(1-alpha)*sp.Rational(q[0],q[0]+R)*Bsafe[0]
S2=(1-alpha)*Bsafe[1]
assert (q[0]+R)*S1+q[1]*S2==M*Kout
assert S1!=sp.zeros(4) and S2!=sp.zeros(4)
psd(S1);psd(I4-S1);psd(S2);psd(I4-S2)
assert S1*S2!=S2*S1
# Spectral bound and all-state checking is exact (all principal minors).
# Secondary quota-error audit for rational h and delta.
tests=0
for h in range(2,21):
    for delta_denom in (16,32,64):
        dd=F(1,delta_denom)
        MM=(4*(h-1)*dd.denominator+dd.numerator-1)//dd.numerator
        weights=[F(i+1,h*(h+1)//2) for i in range(h)]
        quotas=[(MM*z).numerator//(MM*z).denominator for z in weights]
        rr=MM-sum(quotas)
        assert 0<=rr<=h-1 and F(rr,MM)<=dd/4
        tests+=1
print('R58 PASS: complete rational 2-qubit noncommuting QG3/QG4 and 57 resource configurations')
result={
 'version':'R58', 'KST_date':'2026-11-19',
 'theorem':'finite-precision rational positive-local test compiler; certified-input only',
 'general_QMA_hard_quantum_PCP':'NOT_CLOSED',
 'noncommuting_full_matrix_psd_checks':'PASS (all principal minors, exact rational)',
 'weight_total_L1_error':str(ew),'effect_approximation_eta':str(eta),
 'epsilon':str(e),'epsilon_decimal':float(e),
 'damping_alpha':str(alpha),'M':M,'quota_counts':q,'R':R,
 'exact_margin_lower':str(margin),'certified_uniform_margin':str(bound),
 'certified_uniform_margin_decimal':float(bound),
 'nonzero_output_multiplicities':[q[0]+R,q[1]],
 'quota_configurations_verified':tests,
 'all_terms_rational_psd_contractions':True,
 'encoded_completeness_saturated_before_perturbation':True,
 'encoded_completeness_after_perturbation':'PSD exact',
 'physical_soundness_after_perturbation':'PSD exact',
 'noncommuting_after_rationalization':True,
}
with open('R58_FINITE_CHECKS.json','w') as f:json.dump(result,f,indent=2)
print(json.dumps({k:result[k] for k in ('M','R','exact_margin_lower','certified_uniform_margin','quota_configurations_verified')},indent=2))
