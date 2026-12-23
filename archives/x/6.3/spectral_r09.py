#!/usr/bin/env python3
"""Normalized damped-trace tail bounds and continuum dual certification.
No fitted Bethe logarithm or point-spectrum discretization in the proofs.
"""
import json,time
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import spectral_tail_r08 as prev
import spectral_r07 as r
from observables_r03 import rl,ru,outward
from gaussian_helium import PI
from functools import lru_cache
load=r.load; fl=r.rational_floor; ce=r.rational_ceil

@lru_cache(None)
def inputs():
    o=load('observables_r06_results.json');rr=load('spectral_tail_r08_results.json');force=load('tail_force_r09_results.json');a=load(force['source']);M=F(a['mass']);z=F(a['zeta']);L,U=(F(load('energy_r08_trial.json')['lower']),F(load('energy_r08_trial.json')['upper']))
    dl,du=map(F,o['D_exact']);CNlo,CNhi=map(F,o['contact_nuclear_exact']);rem=ce(F(force['exact_remainder_norm_upper']));tr=ce(F(force['trace_error_upper']));
    # Trial nuclear trace mean-square momentum, ratios of exact radial integrals.
    p={}
    for (i,j,k),v in zip(a['exponents'],a['coefficients']):p[i+j+k]=p.get(i+j+k,0)+(-1)**k*v
    dp={i-1:i*v for i,v in p.items() if i};q={i:dp.get(i,0)-z*p.get(i,0) for i in set(p)|set(dp)}
    def norm(x):return sum(F(v*w)*factorial(i+j+2)/(2*z)**(i+j+3) for i,v in x.items() for j,w in x.items())
    qm=ce(norm(q)/norm(p)); # normalized g Fourier momentum moment
    # Exact state trace norm vs trial trace norm using already certified state trace and difference.
    Cplo=fl(max(F(0),rl(CNlo)-tr)**2);Cphi=ce((ru(CNhi)+tr)**2)
    return dict(o=o,M=M,z=z,L=L,U=U,dl=dl,du=du,rem=rem,tr=tr,qm=qm,Cplo=Cplo,Cphi=Cphi,features=[(t,F(k),F(a),F(b)) for t,k,a,b in rr['features']],prior=tuple(map(F,rr['interval'])))

# For k>=K, sqrt(J(k)/D) <= A k^-1/4+B k^-1/2.
@lru_cache(None)
def upper_coeff(K):
    d=inputs();ans=[]
    # Enlarge finite grid of legal comparisons; exact rounding, no optimizer proof needed.
    for n in range(1,64):
        a=F(n,128);b=1-(F(5,2)/(1-2*a)+d['U'])/K
        if b<=0:continue
        A=ce(2/rl(rl(a*b)));B=ce(4*d['rem']/rl(b*d['dl']))
        ans.append((A,B))
    return ans

def upper(K,integral=False):
    d=inputs();terms=[]
    for A,B in upper_coeff(K):
        if integral:terms.append(2*A*A/rl(K)+F(8,3)*A*B/(rl(K)*rl(rl(K)))+B*B/K)
        else:terms.append((A/rl(rl(K))+B/rl(K))**2)
    return min(F(1),min(terms)) if terms and not integral else min(terms) if terms else None

# Reverse comparison and trace lower bound: for k>=K, sqrt(J(k)/D) >= max(0,A k^-1/4-B k^-1/2).
@lru_cache(None)
def lower_coeff(K):
    d=inputs();ans=[]
    for delta in [F(1,64),F(1,32),F(1,16),F(1,8),F(1,4),F(1,2),F(1)]:
        a=F(1,2)+1/d['M']+delta;c0=1/(2*delta)-d['L'];assert c0>0
        # c=k+c0, c+a*qmean <= k*(1+(c0+a*qmean)/K).
        # Sum of two undamped trial trace terms orthogonal, Jensen over q.
        # subtract difference between exact and trial traces, damped-vs-bare trial,
        # and the sum of two exact damped regular remainders.
        A0=rl(8*PI[0]*d['Cplo']/ru(a*(1+(c0+a*d['qm'])/K)))
        Ae=ru(8*PI[1])*d['tr']/rl(rl(a))
        A=fl(2*max(F(0),A0-Ae)/ru(d['du']))
        B=ce(2*(ru(16*PI[1]*d['z']*r.log(F(2))[1]*d['Cphi'])+2*d['rem'])/rl(d['dl']))
        ans.append((A,B))
    return ans

def lower(K,integral=False):
    vals=[]
    for A,B in lower_coeff(K):
        if A<=0:continue
        if integral:
            # On [max(K,(B/A)^4),infty) the lower polynomial is nonnegative before squaring.
            T=max(K,(B/A)**4)
            vals.append(max(F(0),2*A*A/ru(T)-F(8,3)*A*B/(rl(T)*rl(rl(T)))+B*B/T))
        else:vals.append(max(F(0),A/ru(ru(K))-B/rl(K))**2)
    return max(vals+[F(0)])

def prepare():
    d=inputs();fs=d['features'];o=d['o'];g=fl(F(o['dipole_gap_lower']));# keep original normalized moment feature scaling
    # The old feature file includes upper and lower moment constraints and response nodes.
    fdict={}
    for t,k,l,u in fs:
        if (t,k) in fdict:
            ll,uu=fdict[t,k];l=max(l,ll);u=min(u,uu)
        assert l<=u;fdict[t,k]=(l,u)
    for j in range(5,29):
        for f in [F(1),F(3,2)]:
            k=2**j*f;a,b=fdict.get(('r',k),(F(0),F(1)));up=upper(k);lo=lower(k)
            if up is not None:a=max(a,fl(max(F(0),1-up)))
            b=min(b,ce(min(F(1),1-lo)));assert a<=b;fdict['r',k]=(a,b)
    fs=[(t,k,l,u) for (t,k),(l,u) in fdict.items()]
    return g,fs

def main():
    st=time.monotonic();d=inputs();g,fs=prepare();lo,hi=d['prior'];ys=r.makegrid(g,8);rec=[]
    print('feature count',len(fs),'trace mean q²',float(d['qm']),'rem',float(d['rem']),flush=True)
    for K in map(F,[256,1024,4096,16384,262144,16777216,268435456]):
        L,U=r.log(2*K);tl=lower(K,True);tu=upper(K,True);row={'K':str(K),'tail_normalized':[str(fl(tl)),str(ce(tu))],'certificates':[]}
        for sg in [-1,1]:
            co,p=r.proposal(K,ys,fs,sg);val,shift,n,gap=prev.adaptive(K,ys,fs,co,sg);assert gap<=F(1,10**6)
            if sg==-1:
                u=min([b for t,k,a,b in fs if t=='r' and k==K] or [F(1)]);j=-r.log(u)[1] if u>0 else F(0);cand=L+val+max(j,tl);lo=max(lo,cand)
            else:cand=U-val+tu;hi=min(hi,cand)
            row['certificates'].append({'sign':sg,'coefficients':list(map(str,co)),'intercept':str(shift),'objective_lower':str(fl(val)),'candidate':str(fl(cand) if sg==-1 else ce(cand)),'splits':n,'gap':str(ce(gap))});print('K',K,'sign',sg,'candidate',float(cand),'interval',float(lo),float(hi),'tail',float(tl),float(tu),'sec',time.monotonic()-st,flush=True)
        rec.append(row);Path('spectral_r09_results.json').write_text(json.dumps({'features':[[t,str(k),str(a),str(b)] for t,k,a,b in fs],'prior':outward(*d['prior']),'interval':outward(lo,hi),'results':rec},indent=2)+'\n')
    assert lo<=hi
if __name__=='__main__':main()
