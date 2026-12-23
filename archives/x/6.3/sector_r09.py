#!/usr/bin/env python3
"""Increase rank of exact repulsion compression with bisection in rational inertia."""
from fractions import Fraction as F
from pathlib import Path
import json,time
import sympy as s
import sector_r06 as r

def main():
    out=[]
    for N in [6,7,8]:
        st=time.monotonic();p=1;b=r.vectors(N,p);n=len(b);S=s.zeros(n);U=s.zeros(n)
        for i in range(n):
            for j in range(i+1):
                S[i,j]=S[j,i]=sum(F(v*w)*r.overlap(a,c)*r.overlap(d,e) for a,d,v in b[i] for c,e,w in b[j]);U[i,j]=U[j,i]=sum(F(v*w)*r.Uterm(a,c,d,e) for a,d,v in b[i] for c,e,w in b[j])
        assert S==s.diag(*S.diagonal()) and r.inertia(U)[0]==0
        H=s.diag(*[(-2-F(2,k*k))*S[i,i] for i,k in enumerate(range(2,N+1))])+S*U.inv()*S
        comp=-2-F(2,(N+1)**2);a=-2500000;b=int(comp*1000000); best=None
        while a<=b:
            mid=(a+b)//2;beta=F(mid,1000000);nneg,piv=r.inertia(H-beta*S)
            if nneg<=1 and beta<=comp:best=(beta,nneg,piv);a=mid+1
            else:b=mid-1
        beta,nn,piv=best;assert beta<=comp and nn<=1
        print(N,'beta',float(beta),'complement',float(comp),'seconds',time.monotonic()-st,flush=True)
        out.append({'rank':n,'N':N,'beta':str(beta),'complement':str(comp),'negative_pivots':nn,'pivots':list(map(str,piv)),'S':[[str(x) for x in row] for row in S.tolist()],'U':[[str(x) for x in row] for row in U.tolist()]})
        Path('sector_r09_results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
