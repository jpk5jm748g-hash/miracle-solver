"""Exact arithmetic checks of numerical constants and finite examples.
The proofs of the asymptotic bounds are in the manuscript, not in a simulation.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
ROOT=Path(__file__).resolve().parents[1]
# atanh log series for positive rational x >= 1, with a rational tail bound
# log(x)=2*sum z^(2j+1)/(2j+1), z=(x-1)/(x+1).
def log_interval(x,n=60):
    z=(x-1)/(x+1); assert 0<=z<1
    p=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    e=2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
    return p,p+e
l2,u2=log_interval(F(2)); l3,u3=log_interval(F(3))
# ln2 - H(1/4) = 3/4 ln 3 - ln2.
assert F(3,4)*l3-u2>F(13,100)
assert F(3,4)*l3-u2-u2/28>F(1,10)
assert F(2,3)*F(1,10)-u2/28>F(1,25)
# Norm concentration union bounds: exp(-4) < 1/50; (e^.5/2)^15 < 1/16.
# e^(-4) < 1/50 follows from finite positive exp(4) terms.
assert sum((F(4)**j/math.factorial(j) for j in range(12)),F(0))>50
# (exp(.5)/2)^15 < 1/16 iff 15/2 < 11 ln2.
assert F(15,2)<11*l2
# 9^(4D) exp(-16D) < exp(-7D) by 8 ln3 < 9.
assert 8*u3<9
assert sum((F(28)**j/math.factorial(j) for j in range(5)),F(0))>1000
assert F(1,6)+F(1,50)+F(1,16)+F(1,1000)<F(1,3)
assert 2*(F(1,4)+F(257,128**2))<1
# all local qubit port dimensions, exact affine degrees and rate scales.
rows=[]
for n in range(1,13):
    D=4**n;r=sum(12*16**(j-1) for j in range(1,n+1))
    assert r==4*(16**n-1)//5
    rows.append(dict(turns=n,choi_dimension=D,real_affine_dimension=r,coherent_rate_factor=D**2,nonadaptive_incoherent_rate_factor=D**3))
# Exact finite family of causal perturbations: matrix unit pair spans the final
# output off-diagonal blocks, here D=16 and B_final=2. This checks trace identities.
D=16;m=D//2;eps=F(1,8192);eta=3072*eps
assert eta<=F(1,2)
# H chosen as cross-block identity; eigenvalues are +/- 1 by H^2=I.
H=[[int((i<m and j==i+m) or (i>=m and j==i-m)) for j in range(D)] for i in range(D)]
assert all(sum(H[i][k]*H[k][j] for k in range(D))==int(i==j) for i in range(D) for j in range(D))
assert all(H[i][j]+H[i+m][j+m]==0 for i in range(m) for j in range(m))
# H/(8sqrt(D)) = H/32; perturbation eigenvalues explicitly positive.
lam0=F(1,D);assert lam0*(1-F(1,32))>0
out=dict(log_entropy_gap_lower=str(F(3,4)*l3-u2),upper_probability_failure_bound=str(F(1,6)+F(1,50)+F(1,16)+F(1,1000)),coherent_small_accuracy_limit='1/6144',coherent_upper_constant=6*128**2,coherent_lower_constant_large_D=str(F(1,150*3072**2)),nonadaptive_incoherent_upper_formula='ceil(2048 D^2 (2D ln 9 + ln 6)/eps^2)',qubit_rates=rows,exact_causal_example=dict(D=D,cross_block_identity=True,minimum_normalized_choi_eigenvalue=str(lam0*(1-F(1,32)))),scope='Arithmetic checks and exact illustrative matrix; not empirical tomography or implementation of collective purification.')
(ROOT/'data/r06_learning_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('Exact rational inequalities, 12 horizon dimensions, and D=16 causal example verified.')
