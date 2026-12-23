#!/usr/bin/env python3
"""Verified rational spectral-gap certificate using interval Sylvester inertia.
For a finite 2x3, N=2, U=2, V=1 case at theta=(0,0), phi=0.
LDL^T elimination on realification of a rational Gaussian-Hermitian matrix.
All matrix and threshold inputs are exact rationals, and pivot signs are
verified using outward-rounded mpmath interval arithmetic. No eigensolver
output is used to infer eigenvalue counts.
"""
import argparse, json, sys
from fractions import Fraction
from time import perf_counter
import numpy as np
from mpmath import iv
from ed_fci import fock_hamiltonian

def exact_fraction(x):
    f=Fraction(float(x)).limit_denominator(1000000)
    if float(f)!=float(x):
        raise ValueError('entry is not exactly representable as short rational: %s'%x)
    return f

def realify_exact_matrix(H,shift):
    A=H.toarray()
    n=len(A)
    R=np.block([[A.real,-A.imag],[A.imag,A.real]])
    out=[[exact_fraction(R[i,j])-(shift if i==j else 0) for j in range(2*n)] for i in range(2*n)]
    assert all(out[i][j]==out[j][i] for i in range(2*n) for j in range(i))
    return out

def signed_inertia(matrix,dps=90):
    iv.dps=dps
    to_iv=lambda f: iv.mpf(f.numerator)/iv.mpf(f.denominator)
    a=[[to_iv(f) for f in row] for row in matrix]
    n=len(a); positive=negative=0; minabs=1e99
    zero=iv.mpf(0)
    for k in range(n):
        pivot=a[k][k]
        if pivot.a>zero:
            positive+=1; lo=float(pivot.a)
        elif pivot.b<zero:
            negative+=1; lo=-float(pivot.b)
        else:
            raise ArithmeticError(f'interval pivot contains zero at k={k}, pivot={pivot}')
        minabs=min(minabs,lo)
        invpivot=1/pivot
        # Symmetric Schur update; only use lower triangle.
        for j in range(k+1,n):
            t=a[j][k]*invpivot
            for i in range(k+1,j+1):
                a[j][i]-=t*a[i][k]
        if (k+1)%40==0:print('LDL pivots',k+1,'/',n,flush=True)
    return {'positive':positive,'negative':negative,'size':n,'minimum_verified_pivot_distance':minabs,'precision_dps':dps}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--dps',type=int,default=80)
    parser.add_argument('--out',default='')
    args=parser.parse_args()
    H=fock_hamiltonian(2,3,2,2.,1.)
    assert H.shape==(66,66)
    out={'model':'QWZ, Lx=2, Ly=3, N=2, m=-1, U=2, V=1, theta_x=theta_y=phi=0',
         'matrix_size_complex':66, 'precision_dps':args.dps,
         'thresholds':[]}
    start=perf_counter()
    for t in [Fraction(-3377,1000),Fraction(-3204,1000)]:
        print('Certify threshold',str(t),flush=True)
        mat=realify_exact_matrix(H,t)
        r=signed_inertia(mat,args.dps)
        assert r['negative']%2==0 and r['positive']%2==0, 'realification inertia should be doubled'
        r['threshold_fraction']=str(t)
        r['eigenvalues_below_threshold']=r['negative']//2
        out['thresholds'].append(r)
    assert all(r['eigenvalues_below_threshold']==3 for r in out['thresholds']), 'no q=3 gap certification'
    out['gap3_lower_bound_rational']='173/1000'
    out['total_runtime_seconds']=round(perf_counter()-start,3)
    print(json.dumps(out,indent=2))
    if args.out:
        open(args.out,'w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
