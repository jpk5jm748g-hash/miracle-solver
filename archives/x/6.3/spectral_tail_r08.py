#!/usr/bin/env python3
"""Sharper trace-subtracted Rellich tail and adaptive rational continuum duals."""
import inspect,heapq,json
from fractions import Fraction as F
from pathlib import Path
import spectral_r08 as s
import spectral_r07 as r
from observables_r03 import outward

# Existing proof formulas, changing only the proved trace-remainder coefficient.
src=inspect.getsource(r.prepare).replace('bf=16*BN/rl(b)','bf=F(16,3)*BN/rl(b)');assert 'F(16,3)' in src;exec(src,r.__dict__)
src=inspect.getsource(r.tail_upper).replace('bf=16*BN/rl(b)','bf=F(16,3)*BN/rl(b)');assert 'F(16,3)' in src;exec(src,r.__dict__)

def adaptive(K,ys,features,co,sign,tol=F(1,10**6)):
    active=[(f,c) for f,c in zip(features,co) if c];cache={};n=0
    def hv(y):
        if y not in cache:
            lo,hi=r.log(1+K*y);v= sum(c*r.fv(y,f) for f,c in active)
            cache[y]=(lo-v,hi-v) if sign==1 else (-hi-v,-lo-v)
        return cache[y]
    def diff(y,f):
        typ,k,_,_=f
        return k/(1+k*y)**2 if typ=='r' else k if typ=='m' else 2*k*k*y if typ=='q' else 3*k**3*y*y
    def second(y,f):
        typ,k,_,_=f
        return -2*k*k/(1+k*y)**3 if typ=='r' else F(0) if typ=='m' else 2*k*k if typ=='q' else 6*k**3*y
    def lb(a,b):
        d1=sign*K/(1+K*a);d2=sign*K/(1+K*b);dl,du=min(d1,d2),max(d1,d2)
        for f,c in active:
            l=-c*diff(a,f);u=-c*diff(b,f);dl+=min(l,u);du+=max(l,u)
        if dl>=0:return hv(a)[0]
        if du<=0:return hv(b)[0]
        H=max(-sign*K*K/(1+K*a)**2,-sign*K*K/(1+K*b)**2)
        for f,c in active:H+=max(-c*second(a,f),-c*second(b,f))
        return min(hv(a)[0],hv(b)[0])-max(F(0),H)*(b-a)**2/8
    ub=min(hv(y)[1] for y in ys);heap=[]
    for a,b in zip(ys,ys[1:]):heapq.heappush(heap,(lb(a,b),a,b))
    while heap[0][0]<ub-tol and n<100000:
        _,a,b=heapq.heappop(heap);m=(a+b)/2;ub=min(ub,hv(m)[1]);heapq.heappush(heap,(lb(a,m),a,m));heapq.heappush(heap,(lb(m,b),m,b));n+=1
    lower=heap[0][0];shift=r.rational_floor(lower);bound=shift+sum(c*(f[2] if c>=0 else f[3]) for f,c in active)
    return bound,shift,n,ub-lower

def run():
    o,g,dl,du,lo,hi,features=s.prepare();prev=(lo,hi);ys=r.makegrid(g,8);proof=r.makegrid(g,8);out=[]
    for K in map(F,[256,1024,4096,16384,262144,16777216]):
        rec={'K':str(K),'certificates':[]};L,U=r.log(2*K)
        for sign in [-1,1]:
            coeff,p=r.proposal(K,ys,features,sign);bound,shift,n,gap=adaptive(K,proof,features,coeff,sign)
            if sign==-1:
                match=[f[3] for f in features if f[0]=='r' and f[1]==K];u=min(match) if match else F(1);j=-r.log(u)[1] if u>0 else F(0);cand=L+bound+j;lo=max(lo,cand)
            else:
                T=r.tail_upper(K,o,du);cand=U-bound+T/dl if T is not None else hi;hi=min(hi,cand)
            rec['certificates'].append({'sign':sign,'coefficients':list(map(str,coeff)),'intercept':str(shift),'objective_lower':str(r.rational_floor(bound)),'candidate':str(r.rational_floor(cand) if sign==-1 else r.rational_ceil(cand)),'splits':n,'certificate_min_gap_upper':str(r.rational_ceil(gap)),'proposal':p});print('K',K,sign,'splits',n,'gap',float(gap),'candidate',float(cand),'interval',float(lo),float(hi),flush=True)
        out.append(rec);Path('spectral_tail_r08_results.json').write_text(json.dumps({'prior':outward(*prev),'interval':outward(lo,hi),'features':[[t,str(k),str(a),str(b)] for t,k,a,b in features],'proof_grid_subdivisions':8,'results':out},indent=2)+'\n')
    assert lo<=hi
if __name__=='__main__':run()
