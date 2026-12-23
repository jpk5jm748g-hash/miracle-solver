#!/usr/bin/env python3
"""R26 exact arithmetic checks; no microscopic solver or numerical extrapolation.
The near-minimum charge test uses small artificial reservoirs with exact rational
Lipschitz increments. The general physical-C result is the analytic proof.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import comb, ceil, factorial, gcd
from random import Random
import json, platform
R=Path(__file__).resolve().parents[1]/'results'
old=json.loads((R/'R25_exact.json').read_text())
assert old['status']=='PASS' and old['exact_ground_multiplicity']==4
G=F(old['strict_gap4_lower']); ell=F(1386,10000)
assert G==F(342360431,10**9) and F(old['strict_local_noncode_lower'])>ell
D=F(24,1000); sigma=F(1,1000); p=5; d=30
K=comb(d,p)*comb(d-p,p)
expo=D*D/(4*p*sigma*sigma)
assert expo==F(144,5) and K==7571343780
exp_lo=sum((expo**j/factorial(j) for j in range(81)),F(0))
assert 100*K<exp_lo
w=D/2+F(1,100)
a=w/(G-w)
assert w==F(11,500) and a<1
assert G-2*w==F(298360431,10**9)
assert ell-a>F(699,10000)
assert 2*w==F(44,1000)
# Check the rare-island constants using sqrt(B)>=1 and b<=eps/8.
constant_tests=0
for eps in [F(1),F(1,16),F(1,64),F(1,10**6)]:
    for B in [1,2,8,124,2000,10**6]:
        assert eps/4+18*eps/8+9*eps**2/64<3*eps
        # gap denominator in ordered Sylvester equation, for eta<=1.
        for eta in [F(1),F(1,2),F(1,100)]:
            d0=32*B/eps+1-eta
            assert d0>=32*B/eps
            # square of 4 sqrt(B)/d0 <= square of eps/(8 sqrt(B))
            assert F(16*B)/d0**2<=eps**2/(64*B)
            constant_tests+=1
        if eps<=F(1,16):
            assert 1-4*eps-eps**2/(64*B)>F(1,2)
# Exact local Pauli algebra using pairs (real,imag) encoded by Gaussian integers
# in Python complex; all real/imag operands and sums are integers of magnitude <=4,
# hence exact binary64 (no approximate eigenvalues or rounding).
def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
X=[[0]*4 for _ in range(4)];Y=[[0]*4 for _ in range(4)];Z=[[0]*4 for _ in range(4)];D1=[[0]*4 for _ in range(4)]
X[1][2]=X[2][1]=1;Y[1][2]=-1j;Y[2][1]=1j;Z[1][1]=1;Z[2][2]=-1;D1[1][1]=D1[2][2]=1
paulis=[X,Y,Z]
for i,A in enumerate(paulis):
    assert matmul(A,A)==D1
    for j,B in enumerate(paulis):
        AB,BA=matmul(A,B),matmul(B,A)
        assert all(AB[r][c]+BA[r][c]==2*(i==j)*D1[r][c] for r in range(4) for c in range(4))
# Exhaustive near-minimizer tests in units 1/64. For each case the outside
# energy function on available charges has increments bounded by C, but
# need not be convex. The proof must hold even for these adversarial reservoirs.
rng=Random(2602); configurations=near=cases=0
for C64 in (0,32,64,96,128):
    C=F(C64,64); J=ceil(C); bins=list(range(-J-3,J+2)); n=len(bins)
    for choice in range(4):
        increments=[]
        for z in bins:
            x=64*z+rng.randrange(2); y=64*z+rng.randrange(2)
            increments.append((min(x,y),max(x,y)+128))
        Eout=[0]
        for t in range(2*n):
            step=rng.randint(-C64,C64) if choice<3 else (-1)**t*C64
            Eout.append(Eout[-1]+step)
        energies=[]
        for occ in product(range(3), repeat=n):
            val=Eout[sum(occ)]+sum(sum(increments[j][:m]) for j,m in enumerate(occ))
            energies.append((val,occ))
        e=min(val for val,_ in energies); configurations+=len(energies);cases+=1
        for val,occ in energies:
            if val>e+8: continue
            near+=1
            filled=[v for pair,m in zip(increments,occ) for v in pair[:m]]
            unfilled=[v for pair,m in zip(increments,occ) for v in pair[m:]]
            assert filled and unfilled
            aa=max(filled); bb=min(unfilled)
            assert aa<=C64+8 and bb>=-C64-8 and aa-bb<=8
            lam=max(aa,-C64-8)
            z=(lam-32)//64
            assert z in bins
            j=bins.index(z)
            assert increments[j][0]<lam-8 and increments[j][1]>lam and occ[j]==1
# Verify divisibility and the arithmetic Hall obstruction for all lengths in range.
rank_cases=0
for Lx in range(3,61,3):
    for Ly in range(2,61):
        if Ly%3==0: continue
        N=Lx*Ly//3
        assert Lx//gcd(Lx,N)==3
        for q in (1,2,4,5,7,8):
            assert q%3!=0
            assert min(abs(F(c,q)-F(1,3)) for c in range(-2,q+3))>=F(1,3*q)
        rank_cases+=1
# Constants in spectral-weight and susceptibility estimates.
assert 3/F(18)==F(1,6)
assert 2*F(1,6)/18==F(1,54)
assert 8*2*6==96 and 18**2==324
res={'status':'PASS','input_R25_exact_constants_rechecked':True,'gaussian_pair_count':K,'gaussian_exponent':str(expo),'gaussian_failure_bound_strict':'1/100','perturbation_centered_norm':str(w),'projector_distance_upper':str(a),'strict_gap4_lower':str(G-2*w),'cluster_width_upper':str(2*w),'local_noncode_lower_rational':str(ell-a),'local_noncode_reported_strict_lower':'699/10000','rare_patch_constant_tests':constant_tests,'local_pauli_identities':9,'auxiliary_reservoir_cases':cases,'auxiliary_occupation_configurations':configurations,'auxiliary_near_minimizers_checked':near,'flux_arithmetic_cases':rank_cases,'python':platform.python_version(),'scope':'Exact arithmetic and auxiliary finite tests only; microscopic R25 certificate retained, R26 analytic proofs in Main and Supplement; no solver or thermodynamic extrapolation.'}
(R/'R26_exact.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
