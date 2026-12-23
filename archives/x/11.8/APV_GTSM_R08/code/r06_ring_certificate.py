"""Rigorous finite coherent-window ring optimization by rational interval bounds.
Float operations select positive trial vectors only; all reported bounds are exact.
No external solver. Run from anywhere; verification is also independent of floats.
"""
from fractions import Fraction as F
from pathlib import Path
import json, heapq, sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
S=10**14
VS=10**8
TOL=F(1,1000)
def floor(x): return x.numerator//x.denominator
def ceil(x): return -floor(-x)
def coeff(a,l,u,n,upper):
    # Every entry of K(r) is bounded above on [l,u]; lower at l=u.
    rd=ceil if upper else floor
    b=rd(S*(1-l*l)*a); q=a*u
    ans=[]
    for m in range(1,n+1):
        ans.append(m*b)
        b=rd(b*q)
    return ans
def mul(k,v):
    n=len(v)
    return [sum(k[i-j]*v[j] for j in range(i+1)) for i in range(n)]
def tmul(k,w): return mul(k,w[::-1])[::-1]
def trial(k):
    k=np.asarray(k,dtype=float)/S; n=len(k); v=np.ones(n)
    for _ in range(150):
        z=np.convolve(np.convolve(v,k)[:n][::-1],k)[:n][::-1]
        z=z/max(z) if max(z)>0 else np.ones(n)
        if np.max(abs(v-z))<2e-9: v=z;break
        v=z
    return [max(1,round(x*VS)) for x in v]
def upper(a,l,u,n,v=None):
    k=coeff(a,l,u,n,True);v=trial(k) if v is None else v
    assert len(v)==n and min(v)>0
    z=tmul(k,mul(k,v))
    return max(F(x,S*S*y) for x,y in zip(z,v)),v
def lower(a,r,n,v=None):
    k=coeff(a,r,r,n,False);v=trial(k) if v is None else v
    assert len(v)==n and min(v)>0
    w=mul(k,v)
    return F(sum(x*x for x in w),S*S*sum(x*x for x in v)),v
def fmt(x): return str(x)
def solve(a,L,r0):
    n=L-1; r=F(r0); lo,v0=lower(a,r,n)
    # A rational feasible lower bound, plus a complete dyadic cover of [0,1].
    lim=lo*(1+TOL); leaves=[]; todo=[(F(0),F(1))]; steps=0
    while todo:
        l,u=todo.pop(); hi,v=upper(a,l,u,n);steps+=1
        if hi<=lim:
            leaves.append([fmt(l),fmt(u),fmt(hi),v]);continue
        if steps>100000: raise RuntimeError('subdivision cap')
        mid=(l+u)/2
        # If an unexplored interval appears better, improve the feasible lower bound.
        if steps%16==0:
            l2,v2=lower(a,mid,n)
            if l2>lo: lo,v0,r=l2,v2,mid;lim=lo*(1+TOL)
        todo.extend([(l,mid),(mid,u)])
    hi=max(F(t[2]) for t in leaves)
    out={'a':fmt(a),'L':L,'r_feasible':fmt(r),'v_feasible':v0,'lower':fmt(lo),'upper':fmt(hi),'FQ_per_photon_lower':float(4*lo),'FQ_per_photon_upper':float(4*hi),'relative_bracket_width':float(hi/lo-1),'intervals':len(leaves),'leaf_certificates':leaves}
    verify(out);return out
def verify(out):
    a=F(out['a']);n=out['L']-1;r=F(out['r_feasible']);lo=F(out['lower']);hi=F(out['upper'])
    assert 0<=r<=1 and 0<lo<=hi<=lo*(1+TOL)
    assert lower(a,r,n,out['v_feasible'])[0]==lo
    leaves=sorted(out['leaf_certificates'],key=lambda x:F(x[0]));last=F(0);mx=F(0)
    for l,u,ub,v in leaves:
        l,u,ub=map(F,(l,u,ub));assert l==last and l<u<=1
        assert upper(a,l,u,n,v)[0]==ub<=hi
        last=u;mx=max(mx,ub)
    assert last==1 and mx==hi
    return True
if __name__=='__main__':
    path=ROOT/'data/r06_ring_certificate.json'
    if '--verify' in sys.argv:
        for row in json.loads(path.read_text()):verify(row)
        print('Exact integer verification PASS');sys.exit(0)
    results=[]
    for a,guesses in [(F(9,10),['0.716119','0.871599','0.897609']),(F(99,100),['0.752981','0.929838','0.977861'])]:
        for L,r in zip([8,32,128],guesses):
            x=solve(a,L,r);results.append(x);path.write_text(json.dumps(results,separators=(',',':'))+'\n')
            print({k:v for k,v in x.items() if k not in ('leaf_certificates','v_feasible')},flush=True)
