#!/usr/bin/env python3
"""Pure-integer spectral inertia certificate (no floating-point in proof).
Symmetric Bareiss elimination on 132x132 realification of 66x66 Hermitian
fermion Hamiltonian. Stops if any exact division/pivot fails.
"""
import json,time,math,argparse
from fractions import Fraction
from exact_matrix import build_zero_twist_exact,realification_integer_shift

def make_integer_matrix(Hre,Him, threshold):
    mat=realification_integer_shift(Hre,Him,threshold.numerator,threshold.denominator)
    return mat, 2*threshold.denominator

def bareiss_inertia(a):
    n=len(a)
    prev=1
    pos=neg=0
    nonzero_pivots=0
    for k in range(n):
        pivot=a[k][k]
        if pivot==0: raise ArithmeticError(f'zero pivot at {k}; requires symmetric pivot')
        if (pivot>0)==(prev>0):pos+=1
        else: neg+=1
        nonzero_pivots+=1
        for i in range(k+1,n):
            aik=a[i][k]
            for j in range(i,n):
                num=pivot*a[j][i]-a[j][k]*aik
                v,r=divmod(num,prev)
                if r!=0: raise ArithmeticError(f'non-exact Bareiss division k,i,j={k,i,j}')
                a[j][i]=v
            a[i][k]=0
        prev=pivot
        if (k+1)%22==0:
            print('exact Bareiss',k+1,'/',n,'pivot_digits',len(str(abs(pivot))),flush=True)
    return {'positive':pos,'negative':neg,'size':n,
            'last_determinant_sign':1 if prev>0 else -1,
            'last_determinant_decimal_digits':len(str(abs(prev))),
            'all_pivots_nonzero':(nonzero_pivots==n),
            'all_divisions_exact':True}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',default='')
    a=parser.parse_args()
    Hre,Him=build_zero_twist_exact(2,3,2,2,1,-1)
    out={'model':'QWZ Lx=2 Ly=3 N=2 U=2 V=1 zero twists',
         'certificate_type':'exact integer Fock matrix + exact symmetric Bareiss + Sylvester inertia',
         'matrix_dimension_complex':66,'matrix_dimension_real':132,'thresholds':[]}
    t0=time.perf_counter()
    for cutoff in [Fraction(-3377,1000),Fraction(-801,250)]:
        print('Threshold',cutoff,flush=True)
        mat,scale=make_integer_matrix(Hre,Him,cutoff)
        inf=bareiss_inertia(mat)
        assert inf['positive']==126 and inf['negative']==6,inf
        inf['threshold']=str(cutoff);inf['integer_multiplier']=scale
        inf['n_complex_eigenvalues_below_threshold']=inf['negative']//2
        out['thresholds'].append(inf)
    out['gap3_proved_strictly_greater_than']='173/1000'
    out['elapsed_seconds']=time.perf_counter()-t0
    print(json.dumps(out,indent=2))
    if a.out:open(a.out,'w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
