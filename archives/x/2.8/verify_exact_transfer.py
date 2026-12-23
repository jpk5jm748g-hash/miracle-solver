#!/usr/bin/env python3
"""Independent finite check of the 26 Nov coherent-selector construction.
This is a small repetition-code example, not an asymptotic PCP implementation.
All PSD and operator-equality checks below use integer/rational arithmetic.
Eigenvalues and norm reports are illustrative numerical checks only.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import numpy as np


def require_psd(A):
    """Exact symmetric PSD test by rational Schur complements, including null pivots."""
    A = [[Q(int(x)) if isinstance(x, (int, np.integer)) else Q(x) for x in row] for row in A]
    assert all(A[i][j] == A[j][i] for i in range(len(A)) for j in range(len(A)))
    while A:
        n = len(A)
        assert all(A[i][i] >= 0 for i in range(n))
        for i in range(n):
            if A[i][i] == 0:
                assert all(A[i][j] == 0 for j in range(n))
        piv = next((i for i in range(n) if A[i][i] > 0), None)
        if piv is None:
            assert all(x == 0 for row in A for x in row)
            return
        idx = [i for i in range(n) if i != piv]
        A = [[A[i][j] - A[i][piv]*A[piv][j]/A[piv][piv] for j in idx] for i in idx]


def kron(*A):
    out = np.array([[1]], dtype=np.int64)
    for B in A:
        out = np.kron(out, B)
    return out


def block_diag(blocks):
    n = sum(len(A) for A in blocks)
    R = np.zeros((n,n), dtype=np.int64)
    i = 0
    for A in blocks:
        R[i:i+len(A),i:i+len(A)] = A
        i += len(A)
    return R


I2 = np.eye(2,dtype=np.int64)
X = np.array([[0,1],[1,0]],dtype=np.int64)
Z = np.diag([1,-1]).astype(np.int64)
I8 = np.eye(8,dtype=np.int64)
P = kron(Z,Z,I2); Qp = kron(I2,X,X)
assert np.array_equal(P@Qp, -Qp@P)
# Integer units of 1/8 for each E, all real and symmetric.
E = [[4*(I8-P), 4*I8-2*P], [4*(I8-Qp), 3*I8+2*Qp]]
for es in E:
    for A in es:
        require_psd(A); require_psd(8*I8-A)
for z in (0,1):
    A,B = E[0][z],E[1][1-z]
    assert np.any(A@B-B@A)
# Physical order: y0,y1,y2,t0,t1; three quantum bits.
strings = list(product((0,1), repeat=5)); si = {s:i for i,s in enumerate(strings)}
N = len(strings)*8
I = np.eye(N,dtype=np.int64)

def decode(s): return int(sum(s[:3]) >= 2)
def encode(z): return (z,z,z,z,1-z)
def garbage(s): return tuple(a^b for a,b in zip(s,encode(decode(s))))
# Construct each actual term from local basis projectors and small effects.
# 16*g = 2I + E8 on acceptance; 14I on rejection.
terms=[]; psd_checks=0
for j in range(2):
    for i in range(3):
        A=np.zeros((N,N),dtype=np.int64)
        for bit,flag in product((0,1),repeat=2):
            classic=[I2]*5
            classic[i]=np.diag([1-bit,bit])
            classic[3+j]=np.diag([1-flag,flag])
            block=2*I8+E[j][flag] if bit==(flag^j) else 14*I8
            require_psd(block); require_psd(16*I8-block); psd_checks+=2
            A+=kron(*classic,block)
        terms.append(A)
K96=sum(terms)  # 96*(K/M), M=6.
F16=block_diag([E[0][z]+E[1][1-z] for z in (0,1)])  # 16*F0
# Exact isometries, in a 512-dimensional decoded label--quantum--garbage space.
V=np.zeros((N,16),dtype=np.int64)
J=np.zeros((16*32,N),dtype=np.int64)
for z in (0,1):
    for q in range(8): V[8*si[encode(z)]+q,8*z+q]=1
for s in strings:
    for q in range(8): J[(8*decode(s)+q)*32+si[garbage(s)],8*si[s]+q]=1
assert np.array_equal(V.T@V,np.eye(16,dtype=np.int64))
assert np.array_equal(J.T@J,I)
Jtarget=np.zeros((16*32,16),dtype=np.int64)
for i in range(16): Jtarget[i*32,i]=1
assert np.array_equal(J@V,Jtarget)
G16=J.T@kron(F16,np.eye(32,dtype=np.int64))@J
assert np.array_equal(G16,block_diag([E[0][decode(s)]+E[1][1-decode(s)] for s in strings]))
assert np.array_equal(V.T@K96@V,12*np.eye(16,dtype=np.int64)+3*F16)
R=K96-12*I-3*G16
assert np.array_equal(R,block_diag([R[i:i+8,i:i+8] for i in range(0,N,8)]))
wrong_flags=0
for s in strings:
    i=8*si[s]; require_psd(R[i:i+8,i:i+8]); psd_checks+=1
    z=decode(s)
    for j in range(2):
        if s[3+j]!=(z^j):
            wrong_flags+=1
            assert sum(b!=(s[3+j]^j) for b in s[:3])>=2
# Check actual R43 inequalities under a signed off-diagonal perturbation of F.
# F64 = 64*F0 +/- X on label register; exact norm perturbation 1/64.
# Scale the QG residuals by 384, with K/M=K96/96.
groups={}
for s in strings: groups.setdefault(garbage(s),[]).extend(range(8*si[s],8*si[s]+8))
for sign in (-1,1):
    F64=4*F16+sign*kron(X,I8)
    require_psd(F64); require_psd(64*np.eye(16,dtype=np.int64)-F64); psd_checks+=2
    G64=J.T@kron(F64,np.eye(32,dtype=np.int64))@J
    # 3/32+3/128=15/128; 5/32-3/128=17/128.
    # 384*(K/M-15/128 I-D*(F)/2)=4*K96-45I-3G64
    S=4*K96-45*I-3*G64
    # garbage groups contain every potentially coupled pair of classical sectors.
    cover=np.zeros_like(S)
    for ids in groups.values():
        ix=np.ix_(ids,ids); cover[ix]=S[ix]
        require_psd(S[ix]); psd_checks+=1
    assert np.array_equal(S,cover)
    # 384*((17/128)I+F/2-V*KV/M)=51I+3F64-4V*K96*V
    require_psd(51*np.eye(16,dtype=np.int64)+3*F64-4*(V.T@K96@V)); psd_checks+=1

for z,center in ((0,7),(1,8)):
    A=F16[8*z:8*(z+1),8*z:8*(z+1)]-center*I8
    assert np.array_equal(A@A,20*I8) and np.trace(A)==0
energy_F=float(np.linalg.eigvalsh(F16/16)[0]); energy_K=float(np.linalg.eigvalsh(K96/96)[0]); expected=1/8+energy_F/2
assert abs(energy_K-expected)<1e-12
out={
    'scope':'Finite repetition-code selector example only; not an implementation of the classical PCP theorem or proof of general quantum PCP.',
    'physical_qubits':8,'physical_dimension':N,'logical_qubits':4,'logical_dimension':16,
    'local_terms':len(terms),'max_qubits_per_term':4,'classical_sectors':len(strings),
    'incorrect_flag_checks':wrong_flags,'exact_rational_psd_checks':psd_checks+8,
    'recovery_isometry_identity_exact':True,'full_pullback_identity_exact':True,
    'encoded_energy_identity_exact':True,'noncommuting_slots_both_sectors':True,
    'qg_perturbation_checks':2,'perturbation_norm':'1/64',
    'lambda_min_F0_numerical':energy_F,'lambda_min_K_over_M_numerical':energy_K,
    'expected_lambda_min_K_over_M':expected,
    'exact_lambda_min_F0':'(7-2*sqrt(5))/16', 'exact_lambda_min_K_over_M':'(11-2*sqrt(5))/32',
    'centered_square_and_trace_checks':2,'spectral_identity_abs_error':abs(energy_K-expected),
    'status':'PASS'
}
print(json.dumps(out,indent=2))
Path(__file__).with_name('EXACT_TRANSFER_FINITE_CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
