#!/usr/bin/env python3
"""Enumerate exact M=2 conditional-path laws to check local influence bound.
Numerical checks only; the analytic TV-tilt proof is in the article.
"""
import json
from pathlib import Path
import numpy as np
from finite_density_ring_array import ring_data, conditional_kernel

def main():
 rng=np.random.default_rng(1162026)
 w=4;k=2;beta=.9;M=2;J=.043
 data=ring_data(w,k,.73,-1,beta,M,np.array([1.2,.7,1.5,.9]),np.array([.1,-.13,.03,0]))
 d=data['dim']
 bound=float(np.tanh(beta*w*J)); sampled=[]
 for i in range(35):
  old=rng.integers(d,size=M); new=rng.integers(d,size=M)
  # Additional common fixed neighbors can be arbitrarily strong and complex; choose weak J on 3 others
  common=[rng.integers(d,size=M) for _ in range(3)]
  edges=[np.full(w,J)]*4
  A=conditional_kernel(data,[old,*common],edges)
  B=conditional_kernel(data,[new,*common],edges)
  # path probability q0,q1 = A0[q1,q0] A1[q0,q1]
  p=(A[0]*A[1].T).ravel();p/=p.sum()
  q=(B[0]*B[1].T).ravel();q/=q.sum()
  tv=.5*np.sum(np.abs(p-q))
  assert tv <= bound+1e-12
  sampled.append(float(tv))
 result=dict(w=w,k=k,M=M,beta=beta,Jmax=J,certified_influence_upper_bound=bound,
             largest_sampled_exact_TV=max(sampled),sampled_pair_count=len(sampled),
             min_TV=min(sampled),max_to_bound_ratio=max(sampled)/bound)
 out=Path('results/dobrushin_validation.json');out.write_text(json.dumps(result,indent=2))
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
