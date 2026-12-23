"""Exact unbounded-step search in three specified product-formula families.
Numerical matrix test of the selected merged circuit; noise model hypothetical.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
from exact_certificate import ring,comm,bound
from circuit import matrix
from simulate import ring as dense_ring,norm
P=Path(__file__).parent

def main():
    A,B=ring(-1); C=comm(A,B); ab=bound(comm(A,C)); bb=bound(comm(B,C)); eta=F(1,10**6); eps=F(1,100)
    rows=[]; allfeasible=[]
    for name,c,p,extra in [('Lie',bound(C)/2,1,0),('Strang-A',ab/24+bb/12,2,12),('Strang-B',bb/24+ab/12,2,4)]:
        maxr=int((eps/eta-extra)//16); feasible=[]
        for r in range(1,maxr+1):
            gates=16*r+extra; total=c/r**p+eta*gates
            if total<=eps: feasible.append((gates,total,r,name))
        allfeasible+=feasible
        rows.append({'family':name,'constant':str(c),'last_possible_r':maxr,'feasible_count':len(feasible),'min': [feasible[0][0],str(feasible[0][1]),feasible[0][2]] if feasible else None})
    gates,total,r,name=min(allfeasible); assert name=='Strang-B' and r==12 and gates==196
    # B-half, [A-full, B-full] ... B-half, with all commuting blocks merged.
    seq=[]; n=4
    def bx(f):
        seq.extend(('rx',i,1.4*f/r) for i in range(n))
    def az():
        for i in range(n):
            j=(i+1)%n; seq.extend([('cx',i,j),('rz',j,.9*(-1 if i==n-1 else 1)/r),('cx',i,j)])
    bx(.5)
    for i in range(r):az();bx(.5 if i==r-1 else 1.)
    assert len(seq)==gates
    U=np.eye(2**n,dtype=complex)
    for g in seq:U=matrix(g,n)@U
    A,B=dense_ring(n,-1); S=expm(-.5j*B/r)@expm(-1j*A/r)@expm(-.5j*B/r)
    err=norm(U-np.linalg.matrix_power(S,r)); assert err<1e-11
    trueerr=norm(U-expm(-1j*(A+B))); assert trueerr<float(total)
    lines=['OPENQASM 3.0;','include "stdgates.inc";',f'qubit[{n}] q;']
    for op,i,p in seq:lines.append(f'cx q[{i}], q[{p}];' if op=='cx' else f'{op}({p:.17g}) q[{i}];')
    (P/'twisted_ring_merged.qasm').write_text('\n'.join(lines)+'\n')
    data={'families':rows,'winner':{'family':name,'steps':r,'gates':gates,'total_exact':str(total),'total_float':float(total),'dense_matrix_residual':err,'dense_ideal_algorithm_error':trueerr},'scope':'all positive integer step counts in three specified gate-count families, conservative certificates; not all circuits'}
    (P/'merged_optimizer.json').write_text(json.dumps(data,indent=2)+'\n'); print(json.dumps(data,indent=2))
if __name__=='__main__':main()
