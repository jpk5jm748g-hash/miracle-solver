"""Exact arithmetic checks for the R07 adaptive Assouad proof.
These finite checks illustrate the analytic inequalities, not a proof by sampling.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
D=4; m=2; ell=2; L=m*ell; eta=F(1,2)
# rho_W = I/D + eta H_W/(8 D sqrt(D)); all 16 signs are good.
def rho(w):
    M=[[F(i==j,D) for j in range(D)] for i in range(D)]
    for k,s in enumerate(w):
        i,j=divmod(k,ell); j+=m
        M[i][j]=M[j][i]=eta*s/(8*D*2)
    return M
# joint projective measurements in pairwise +/- bases, exact probabilities
# for one-copy or two-copy outcomes. Different fixed pairings of basis indices.
def probs(M,t,order):
    def e(a,b):
        z=F(1)
        for _ in range(t):
            z*=M[a%D][b%D]; a//=D; b//=D
        return z
    out=[]
    for a,b in zip(order[::2],order[1::2]):
        p=(e(a,a)+e(b,b))/2; c=e(a,b)
        out += [p+c,p-c]
    assert sum(out)==1 and min(out)>0
    return out

def chi(p,q): return sum((a-b)**2/b for a,b in zip(p,q))
def C(t):return sum(F(comb(t,s),4**s)*F(3,2)**(t-s)*F(1,2)**(s-1) for s in range(1,t+1))
maxrat={}; count=0
for t in (1,2,3):
    n=D**t
    # reversal pairing includes entangled joint measurement outcomes for t>1
    orders=[list(range(n)),[a for i in range(n//2) for a in (i,n-1-i)]]
    worst=F(0)
    for order in orders:
        for w in product((-1,1),repeat=L):
            p=probs(rho(w),t,order)
            total=F(0)
            for k in range(L):
                v=list(w); v[k]*=-1
                q=probs(rho(v),t,order)
                total+=chi(p,q); count+=1
            bound=eta**2/(8*D) if t==1 else 2**t*C(t)**2*eta**2/D
            assert total<=bound
            worst=max(worst,total/bound)
    maxrat[str(t)]=str(worst)
# analytic constant checks: delta <= 1/64; expected Hamming bounds disjoint
assert F(1,2)*(1-F(2,64)-F(1,16))>F(5,12)+F(7,12)*F(1,64)
assert F(3072,1536)==2
out={'directed_chi_square_checks':count,'D':D,'eta':str(eta),'max_ratio_to_bound':maxrat,'bounded_block_constants':{str(t):str(C(t)) for t in range(1,9)},'assouad_expected_hamming_lower_fraction':str(F(1,2)*(1-F(2,64)-F(1,16))),'success_based_upper_fraction':str(F(5,12)+F(7,12)*F(1,64)),'scope':'finite arithmetic checks; general proof in manuscript'}
(ROOT/'data/r07_adaptive_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
