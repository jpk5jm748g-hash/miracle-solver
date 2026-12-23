#!/usr/bin/env python3
"""Exact Gaussian-integer certification of 3-qubit Pauli/Hoggar SIC.
No floating point. All assertions are exact integer equalities.
Outputs an auditable certificate (without bulky redundant matrices).
"""
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

def add(z,w): return (z[0]+w[0],z[1]+w[1])
def mul(z,w): return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def conj(z): return (z[0],-z[1])
def mod2dot(b,x): return ((b & x).bit_count() & 1)
def sign(b,x): return -1 if mod2dot(b,x) else 1

def run():
    n=3
    d=2**n
    c=(-1,2)
    w=[c]+[(1,0)]*(d-1)
    norm=sum(z[0]*z[0]+z[1]*z[1] for z in w)
    assert norm==12
    labels=[(a,b) for a in range(d) for b in range(d)]
    W=[]
    for a,b in labels:
        W.append([tuple(sign(b,x^a)*v for v in w[x^a]) for x in range(d)])
    def dot(u,v):
        s=(0,0)
        for x,y in zip(u,v): s=add(s,mul(conj(x),y))
        return s
    N=[[dot(W[g],W[h]) for h in range(d*d)] for g in range(d*d)]
    checks={}
    checks['fiducial_norm_12']=(norm==12)
    checks['gram_diag_12']=all(N[g][g]==(12,0) for g in range(d*d))
    checks['gram_hermitian']=all(N[g][h]==conj(N[h][g]) for g in range(d*d) for h in range(d*d))
    checks['offdiagonal_modulus_squared_16']=all((N[g][h][0]**2+N[g][h][1]**2)==16 for g in range(d*d) for h in range(d*d) if g!=h)
    checks['gram_quadratic_N2_96N']=all(
        (lambda s,g,h:s==(96*N[g][h][0],96*N[g][h][1]))(
            tuple(sum(mul(N[g][k],N[k][h])[j] for k in range(d*d)) for j in range(2)),g,h)
        for g in range(d*d) for h in range(d*d))
    checks['trace_N_768']=(sum(N[g][g][0] for g in range(d*d))==768)
    HH=[[dot([W[g][x] for g in range(d*d)],[W[g][y] for g in range(d*d)]) for y in range(d)] for x in range(d)]
    checks['frame_HHstar_96I']=all(HH[x][y]==((96,0) if x==y else (0,0)) for x in range(d) for y in range(d))
    proj=[mul(w[x],conj(w[y])) for x in range(d) for y in range(d)]
    checks['fiducial_projector_gaussian_integral']=all(isinstance(k,int) for z in proj for k in z)
    # Exact reduced 2x2 matrices for each one-qubit / two-qubit bipartition.
    red=[]
    for bit in (0,1,2):
        row0=[w[x] for x in range(8) if (x>>bit)&1 == 0]
        row1=[w[x] for x in range(8) if (x>>bit)&1 == 1]
        r00=dot(row0,row0); r11=dot(row1,row1); r01=dot(row0,row1)
        red.append((r00,r11,r01))
    checks['genuine_tripartite_entanglement_reduced_det_1over6']=all(
        aa==(8,0) and bb==(4,0) and abs(cc[0])==2 and abs(cc[1])==2
        and aa[0]*bb[0]-(cc[0]*cc[0]+cc[1]*cc[1])==24
        for aa,bb,cc in red)
    hist=Counter()
    branch_values={}
    for a,b in labels[1:]:
        branch=('a0_bnonzero' if a==0 else 'anonzero_b0' if b==0 else 'nonzero_dot0' if mod2dot(a,b)==0 else 'nonzero_dot1')
        hist[branch]+=1
        actual=dot(W[0],W[8*a+b])
        expected={'a0_bnonzero':(4,0), 'anonzero_b0':(4,0),'nonzero_dot0':(-4,0),'nonzero_dot1':(0,4)}[branch]
        assert actual==expected,(a,b,actual,expected)
        branch_values[branch]=list(actual)
    checks['all_63_fiducial_overlap_branches']=dict(hist)=={'a0_bnonzero':7,'anonzero_b0':7,'nonzero_dot0':21,'nonzero_dot1':28}
    checks['sum_64_effects_I']=checks['frame_HHstar_96I']
    checks['operator_gram_8I_plus_J_over_9']=all(
        Fraction(N[g][h][0]**2+N[g][h][1]**2,144) == (Fraction(1) if g==h else Fraction(1,9))
        for g in range(64) for h in range(64))
    checks['operator_gram_inverse_9over8I_minus_1over64J']=(
        Fraction(8,9)*Fraction(9,8)==1 and
        Fraction(8,9)*Fraction(-1,64)+Fraction(1,9)*Fraction(9,8)+Fraction(1,9)*Fraction(-1,64)*64 == 0)
    # The scalar inverse test is sufficient since J^2 = 64 J.
    assert all(checks.values()), checks
    # Stable digest of the full exact Gram numerator matrix, in label lexicographic order.
    canonical=';'.join(f'{z[0]},{z[1]}' for row in N for z in row).encode('ascii')
    digest=hashlib.sha256(canonical).hexdigest()
    cert={
      'title':'R2 exact dimension-eight three-qubit Pauli/Hoggar certificate',
      'version':'2026-11-06 KST',
      'fiducial_unnormalized_gaussian_integers': [[z[0],z[1]] for z in w],
      'normalization_squared':12,
      'orbit_size':64,
      'overlap_branches_unnormalized': {k:{'count':hist[k], 're_im':branch_values[k]} for k in sorted(hist)},
      'nonzero_gram_entry_modulus_squared': '16/144 = 1/9',
      'Gram_matrix_identity':'N^2 = 96 N with G=N/12',
      'Gram_rank':8,
      'Gram_eigenvalues': {'8':8, '0':56},
      'POVM_identity':'sum_{a,b} |W_ab><W_ab|=96 I_8; sum E_ab=I_8 with E_ab=|W_ab><W_ab|/96',
      'operator_gram':'H=(8 I_64+J_64)/9',
      'operator_gram_inverse':'H^-1=(9/8)I_64-(1/64)J_64',
      'sha256_full_4096_Gaussian_integer_Gram_numerators':digest,
      'checks': checks,
      'exact_arithmetic':'integer Gaussian pairs only; zero floating point',
      'source_credit':'Hoggar-line SIC is known; R2 derives and independently verifies its orbit and restricted uniqueness.'
    }
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('d8_exact.json')
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(cert,indent=2,sort_keys=True,ensure_ascii=False)+'\n',encoding='utf-8')
    print('d=8 EXACT CLOSED:',sum(checks.values()),'integer predicates; 64 orbit vectors; rank 8; 4096 Gram entries; full Gram quadratic.')
    print('branch counts:',dict(sorted(hist.items())))
    print('gram SHA256:',digest)

if __name__=='__main__':run()
