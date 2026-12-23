"""Exact modular rank and outward interval finite ring-design certificate."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
from mpmath import iv
from verify import ray_matrix
iv.dps=60

def modular_rank(M,p=101):
    A=np.array(M,dtype=np.int64)%p; r=0
    for j in range(A.shape[1]):
        piv=next((i for i in range(r,A.shape[0]) if A[i,j]),None)
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]; A[r]=(A[r]*pow(int(A[r,j]),-1,p))%p
        for i in range(r+1,A.shape[0]):
            if A[i,j]: A[i]=(A[i]-A[i,j]*A[r])%p
        r+=1
    return r

def ring(n):
    q=iv.mpf(199)/200; d=iv.mpf(9)/10; z=iv.sin(iv.pi/(2*n))**2; r=q*(1-z)
    S=d*r**n; A=z*(1-r**n)/(1-r); return S,A,A/S

def main():
    assert Fraction(9,10)*Fraction(199,200)**118<Fraction(1,2)
    feasible=[]
    for n in range(2,118):
        S,A,C=ring(n)
        if S.a>=iv.mpf(1)/2: feasible.append(n)
        else: assert S.b<iv.mpf(1)/2
    assert 112 in feasible
    S,A,C=ring(112)
    gap=min((ring(n)[2]-C).a for n in feasible if n!=112)
    assert gap>0
    M,_=ray_matrix(4); rank=modular_rank(M)
    assert rank==64
    out={'arithmetic':'mpmath.iv outward intervals, 60 decimal digits; exact Fraction cutoff; modular rank over prime 101','feasible_min_N':min(feasible),'feasible_max_N':max(feasible),'feasible_count':len(feasible),'certified_optimum_N':112,'objective_interval':str(C),'minimum_competitor_gap_lower':str(gap),'rank_mod_101':rank,'rank_over_R':64}
    Path(__file__).with_name('certificate.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
if __name__=='__main__': main()
