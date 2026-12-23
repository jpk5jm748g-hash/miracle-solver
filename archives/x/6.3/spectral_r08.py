#!/usr/bin/env python3
"""Add exact inverse-cubic moment and source-transferred response constraints.
R07 continuum proof generalized to a cubic feature, then reoptimized.
"""
import json,inspect
from pathlib import Path
from fractions import Fraction as F
import spectral_r07 as r
from observables_r03 import outward
from functools import lru_cache

def load(p):return json.loads(Path(p).read_text())
# Modify explicit formulas in R07's LP/proof functions; preserve R07 source unchanged.
# Cubic curvature magnitude is bounded by 6*k^3*b on [a,b].
src=inspect.getsource(r.proposal).replace('else u*u','else u*u if typ==\'q\' else u*u*u');assert 'u*u*u' in src;exec(src,r.__dict__)
src=inspect.getsource(r.certify).replace("(typ=='q' and c<0)","(typ in ('q','c') and c<0)");assert "('q','c')" in src;exec(src,r.__dict__)
oldfv=r.fv;oldfv2=r.fv2
def fv(y,f):return (y*f[1])**3 if f[0]=='c' else oldfv(y,f)
def fv2(a,b,f):return 6*f[1]**3*b if f[0]=='c' else oldfv2(a,b,f)
r.fv=fv;r.fv2=fv2

def prepare():
    o,_,g,dl,du,lo,hi,features=r.prepare();prior=load('spectral_r07_results.json');lo,hi=map(F,prior['interval']);rr=load('response_r08_results.json');resp={F(x['k']):tuple(map(F,x['G'])) for x in rr['points']}
    new=[]
    for typ,k,a,b in features:
        if typ=='r' and k in resp:
            l,u=resp[k];a=max(a,r.rational_floor(k*l/du));b=min(b,r.rational_ceil(k*u/dl))
        assert a<=b;new.append((typ,k,a,b))
    a,b=map(F,load('isotope_r08_results.json')['dipole_moment']['inverse_cubic_moment']);new.append(('c',g,r.rational_floor(g**3*a),r.rational_ceil(g**3*b)))
    return o,g,dl,du,lo,hi,new

def run():
    o,g,dl,du,lo,hi,features=prepare();prev=(lo,hi);ys=r.makegrid(g,8);ys2=r.makegrid(g,32);out=[]
    for K in map(F,[256,1024,4096,16384,262144,16777216]):
        L,U=r.log(2*K);rec={'K':str(K),'certificates':[]}
        for sign in [-1,1]:
            coeff,p=r.proposal(K,ys,features,sign);bound,shift,n=r.certify(K,ys2,features,coeff,sign)
            if sign==-1:
                matches=[f[3] for f in features if f[0]=='r' and f[1]==K];u=min(matches) if matches else F(1);j=-r.log(u)[1] if u>0 else F(0);cand=L+bound+j;lo=max(lo,cand)
            else:
                T=r.tail_upper(K,o,du);cand=U-bound+T/dl if T is not None else hi;hi=min(hi,cand)
            rec['certificates'].append({'sign':sign,'coefficients':list(map(str,coeff)),'intercept':str(shift),'objective_lower':str(r.rational_floor(bound)),'candidate':str(r.rational_floor(cand) if sign==-1 else r.rational_ceil(cand)),'active':n,'proposal':p});print('K',K,'sign',sign,'candidate',float(cand),'interval',float(lo),float(hi),flush=True)
        out.append(rec)
        Path('spectral_r08_results.json').write_text(json.dumps({'prior':outward(*prev),'interval':outward(lo,hi),'features':[[t,str(k),str(a),str(b)] for t,k,a,b in features],'proof_grid_subdivisions':32,'results':out},indent=2)+'\n')
    assert lo<=hi
if __name__=='__main__':run()
