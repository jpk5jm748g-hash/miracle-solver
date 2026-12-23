#!/usr/bin/env python3
"""Source transfer after positive response evaluation; residual-minimized upper resolvent.
Frozen rational matrix intervals from R06, new exact checks of every trial.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from observables_r03 import outward,ru,rl
import response_r06 as r

def load(p):return json.loads(Path(p).read_text())
def source_bounds(a,L,U,beta):
    e=F(a['rayleigh']);v=F(a['variance_upper']);eps=e-L
    q=min(v/(beta-e)**2,eps/(beta-U));assert 0<=q<1
    d2=2*q/(1+rl(1-q))
    # ||P d||^2 <=4<T> and H >= a T - 5/(2(1-a)) in antisymmetric sector
    opts=[4*(eps+(U+F(5,2)/(1-t))*d2)/t for t in (F(j,100) for j in range(1,100))]
    return eps,ru(min(opts)),ru(d2)
def run():
    data=load('response_r06_matrix.json');obs=load('observables_r06_results.json');prev=load('response_r06_refined_results.json');old=load('response_r06_results.json');src=load(data['source']);L,U=map(F,obs['energy_interval']);beta=F(obs['beta']);e=F(src['rayleigh']);eps,d,d0=source_bounds(src,L,U,beta);g=-F(43,20)-e;assert g>0
    S,B,Q,b,c=[data[k] for k in ['S','B','Q','b','c']];ml,mu=map(F,data['P2']);Dlo,Dhi=map(F,obs['D_exact']);SS,BB,QQ=map(r.midpoint,(S,B,Q));bv,cv=map(r.midpoint,(b,c));ds=np.sqrt(SS.diagonal());ss=SS/ds[:,None]/ds[None,:];bb=BB/ds[:,None]/ds[None,:];qq=QQ/ds[:,None]/ds[None,:];bs=bv/ds;cs=cv/ds
    oldmap={p['k']:p for p in old['points']};out=[];count=0
    def proposal(M,u):return [round(float(x)*r.C) for x in np.linalg.solve(M,u)/ds]
    for p in prev['points']:
        k=F(p['k']);kf=float(k);gf=float(g);o=oldmap[p['k']]
        ynew=proposal(qq+(kf-gf)*bb-kf*gf*ss,cs-gf*bs)
        def vals(y):return r.quad(y,S),r.quad(y,B),r.quad(y,Q),r.calc(y,b),r.calc(y,c)
        lo=F(0);hi=mu
        for y in (o['coeff_R'],ynew,o['coeff_G']):
            s,Bq,Qq,bq,cq=vals(y)
            Rl=2*bq[0]-Bq[1]-k*s[1];Rh=2*bq[1]-Bq[0]-k*s[0]
            residual=mu+Qq[1]+2*k*Bq[1]+k*k*s[1]-2*(cq[0]+k*bq[0]);assert residual>=0
            Rh+=residual/(g+k)
            gl=max(F(0),ml-k*Rh,2*cq[0]-Qq[1]-k*Bq[1]);gu=mu-k*max(F(0),Rl)
            lo=max(lo,gl);hi=min(hi,gu)
        assert 0<=lo<=hi
        # Atrue=A0+(e-E)I; response monotone with A, scalar difference bounded uniformly.
        gu=hi+mu*eps*k/(g+k)**2
        gl=max(F(0),rl(lo)-d)**2;gu=(ru(gu)+d)**2
        # also intersect legacy exact-state bounds
        a,b0=map(F,p['G']);new=(max(a,gl),min(b0,gu));assert new[0]<=new[1]
        count+=new[1]-new[0]<b0-a
        out.append({'k':p['k'],'G':outward(*new),'new_only':outward(gl,gu),'coeff_minRupper':ynew,'trial_G':outward(lo,hi)})
    result={'source':data['source'],'basis_size':len(S),'source_norm_error':str(d),'wavefunction_norm_error':str(d0),'energy_error':str(eps),'trial_gap_lower':str(g),'improved_nodes':count,'points':out}
    Path('response_r08_results.json').write_text(json.dumps(result,separators=(',',':'))+'\n');print('new source norm error',float(d),'nodes improved',count,'of',len(out),flush=True)
    for k in ['1','8','64','512','4096']:
        x=next((p for p in out if p['k']==k),None);a=next((p for p in prev['points'] if p['k']==k),None)
        if x:print(k,list(map(float,map(F,a['G']))),list(map(float,map(F,x['G']))),flush=True)
if __name__=='__main__':run()
