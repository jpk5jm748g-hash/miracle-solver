#!/usr/bin/env python3
"""R14: quality-heralded two-link repeater, exact renewal and policy certificates.
All example parameters are synthetic. No hardware calibration is inferred.
"""
from fractions import Fraction as F
from pathlib import Path
from math import exp, log2, log
import json, random, math
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; OUT=ROOT/'results';FIG.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
checks=0
def check(v,why):
    global checks
    if not v:raise AssertionError(why)
    checks+=1
qa=.30; qb=.20; a=1-qa; b=1-qb; s=1-a*b
DT=.001; TC=.0004; go=80.
# Label probabilities are conditional on success; efficiency at fixed q is independent of class.
# ('good','poor') indicators are trusted classical herald records, not inferred knowledge.
piA=(.5,.5); piB=(.65,.35)
visA=(1.,.94);visB=(1.,.96)
gamA=(50.,450.);gamB=(20.,300.)
labels=('good','poor')

def h2(x):
    if x<=0 or x>=1:return 0.
    return -x*log2(x)-(1-x)*log2(1-x)
def yieldvis(v):return 1-h2((1+v)/2)
def w0():return sum(piA[z]*piB[u]*yieldvis(visA[z]*visB[u]*exp(-go*TC)) for z in range(2) for u in range(2))
def w(branch,z,d):
    if branch=='A':
        return sum(piB[u]*yieldvis(visA[z]*visB[u]*exp(-gamA[z]*DT*d-go*TC)) for u in range(2))
    return sum(piA[u]*yieldvis(visA[u]*visB[z]*exp(-gamB[z]*DT*d-go*TC)) for u in range(2))
def marg(branch,z,d):
    return (qb*w('A',z,d)/(DT+qb*TC) if branch=='A' else qa*w('B',z,d)/(DT+qa*TC))
def ledger(KA,KB):
    P=qa*qb/s*(1+sum(piA[z]*sum(b**d for d in range(1,KA[z]+1)) for z in range(2)) +sum(piB[z]*sum(a**d for d in range(1,KB[z]+1)) for z in range(2)))
    L=(1+qa*b*sum(piA[z]*sum(b**d for d in range(KA[z])) for z in range(2))+qb*a*sum(piB[z]*sum(a**d for d in range(KB[z])) for z in range(2)))/s
    W=qa*qb/s*(w0()+sum(piA[z]*sum(b**d*w('A',z,d) for d in range(1,KA[z]+1)) for z in range(2))+sum(piB[z]*sum(a**d*w('B',z,d) for d in range(1,KB[z]+1)) for z in range(2)))
    return P,L,W,DT*L+TC*P

def rate(KA,KB):
    p,l,w_,t=ledger(KA,KB)
    return w_/t

def policy_from_rate(r,maxK=500):
    KA=[];KB=[]
    for branch, ks in [('A',KA),('B',KB)]:
        for z in range(2):
            d=1
            while d<=maxK and marg(branch,z,d)>r:
                d+=1
            if d>maxK: raise ValueError('cutoff max hit')
            ks.append(d-1)
    return KA,KB

def global_optimum():
    low=0.;hi=1./DT
    for _ in range(80):
        mid=(low+hi)/2
        ka,kb=policy_from_rate(mid)
        p,l,w_,t=ledger(ka,kb)
        if w_-mid*t>0:low=mid
        else:hi=mid
    ka,kb=policy_from_rate((low+hi)/2)
    return ka,kb,rate(ka,kb)
ka,kb,r=global_optimum()
print('GLOBAL',ka,kb,r)
for j,kk in [('A',ka),('B',kb)]:
    for z in range(2):
        k=kk[z]
        mlo=(marg(j,z,k) if k else float('inf'))
        mhi=marg(j,z,k+1)
        print('MARG',j,z,k,mlo-r,r-mhi)
        check(k==0 or mlo>=r-1e-10,'marginal lower');check(mhi<=r+1e-10,'marginal upper')

# Strong comparison: label-blind branch cutoff pair across all four quality classes.
def common_rate(i,j):return rate([i,i],[j,j])
common_best=max((common_rate(i,j),i,j) for i in range(64) for j in range(64))
common=common_best[0]
never=rate([300,300],[300,300])
print('BLIND',common_best,'NEVER',never,'GAIN',100*(r/common-1))
check(r>common+1e-5,'quality advantage positive')

# Independently re-derive episode P,L for exact rational randomized label weights.
rng=random.Random(14023)
for _ in range(2500):
    qaF=F(rng.randint(1,8),10);qbF=F(rng.randint(1,8),10)
    aF=1-qaF;bF=1-qbF;sF=1-aF*bF
    pAF=F(rng.randint(1,9),10);pBF=F(rng.randint(1,9),10)
    piAF=[pAF,1-pAF];piBF=[pBF,1-pBF]
    kAF=[rng.randrange(6) for _ in range(2)];kBF=[rng.randrange(6) for _ in range(2)]
    P=qaF*qbF/sF*(1+sum(piAF[z]*sum((bF**d for d in range(1,kAF[z]+1)),F(0)) for z in range(2))+sum(piBF[z]*sum((aF**d for d in range(1,kBF[z]+1)),F(0)) for z in range(2)))
    failures=qaF/sF*sum(piAF[z]*bF**(kAF[z]+1) for z in range(2))+qbF/sF*sum(piBF[z]*aF**(kBF[z]+1) for z in range(2))
    check(P+failures==1,'P ledger exact rational')
    L=(1+qaF*bF*sum(piAF[z]*sum((bF**d for d in range(kAF[z])),F(0)) for z in range(2))+qbF*aF*sum(piBF[z]*sum((aF**d for d in range(kBF[z])),F(0)) for z in range(2)))/sF
    # Alternative tail-sum E[length]: 1/s for first herald + stored-link attempts.
    check(L==1/sF+qaF*bF/sF*sum(piAF[z]*(1-bF**kAF[z])/qbF for z in range(2))+qbF*aF/sF*sum(piBF[z]*(1-aF**kBF[z])/qaF for z in range(2)), 'L ledger rational')
    # full PGF check derivative wrt first nonempty event variable at z=1 by direct weighted lengths
    Hs=qaF*qbF*(1+sum(piAF[z]*sum((bF**d for d in range(1,kAF[z]+1)),F(0)) for z in range(2))+sum(piBF[z]*sum((aF**d for d in range(1,kBF[z]+1)),F(0)) for z in range(2)))
    Hf=qaF*sum(piAF[z]*bF**(kAF[z]+1) for z in range(2))+qbF*sum(piBF[z]*aF**(kBF[z]+1) for z in range(2))
    Hprime=qaF*qbF*(sum(piAF[z]*sum((d*bF**d for d in range(1,kAF[z]+1)),F(0)) for z in range(2))+sum(piBF[z]*sum((d*aF**d for d in range(1,kBF[z]+1)),F(0)) for z in range(2)))+qaF*sum(piAF[z]*kAF[z]*bF**(kAF[z]+1) for z in range(2))+qbF*sum(piBF[z]*kBF[z]*aF**(kBF[z]+1) for z in range(2))
    check(Hs+Hf==sF,'PGF normalization')
    check(L==1/sF+Hprime/sF,'PGF derivative')

# Finite MDP backward induction exactly matches marginal-optimal threshold at trial 1...H.
# For fixed target rate r, each branch optimizes reward-minus-r*time.
for H in (25,60,100):
  for j in ('A','B'):
    for z in range(2):
      q=qb if j=='A' else qa
      future=0.
      for d in range(H,0,-1):
        continue_val=q*w(j,z,d)-r*(DT+q*TC)+(1-q)*future
        future=max(0.,continue_val)
      kcheck=sum(1 for d in range(1,H+1) if marg(j,z,d)>r)
      valdirect=sum((1-q)**(d-1)*(q*w(j,z,d)-r*(DT+q*TC)) for d in range(1,kcheck+1))
      check(abs(future-valdirect)<1e-10,'Bellman independent DP')

# Rigorous interval arithmetic strict inequalities using only rational parameter strings.
mp.iv.dps=62
iv=mp.iv
qaI=iv.mpf(3)/10; qbI=iv.mpf(1)/5; aI=1-qaI; bI=1-qbI; sI=1-aI*bI
DTI=iv.mpf(1)/1000; TCI=iv.mpf(1)/2500; goI=iv.mpf(80)
piAI=(iv.mpf(1)/2,iv.mpf(1)/2);piBI=(iv.mpf(13)/20,iv.mpf(7)/20)
visAI=(iv.mpf(1),iv.mpf(47)/50);visBI=(iv.mpf(1),iv.mpf(24)/25)
gamAI=(iv.mpf(50),iv.mpf(450));gamBI=(iv.mpf(20),iv.mpf(300))
ZERO=iv.mpf(0)
def ivh2(z):return -(z*iv.log(z)+(1-z)*iv.log(1-z))/iv.log(2)
def ivy(v):
    z=(1+v)/2
    return 1-ivh2(z)
def ivw0():
    return sum((piAI[z]*piBI[u]*ivy(visAI[z]*visBI[u]*iv.exp(-goI*TCI)) for z in range(2) for u in range(2)),ZERO)
def ivw(j,z,d):
    if j=='A':return sum((piBI[u]*ivy(visAI[z]*visBI[u]*iv.exp(-gamAI[z]*DTI*d-goI*TCI)) for u in range(2)),ZERO)
    return sum((piAI[u]*ivy(visAI[u]*visBI[z]*iv.exp(-gamBI[z]*DTI*d-goI*TCI)) for u in range(2)),ZERO)
def ivm(j,z,d):
    return (qbI*ivw(j,z,d)/(DTI+qbI*TCI) if j=='A' else qaI*ivw(j,z,d)/(DTI+qaI*TCI))
def ivrate(KA,KB):
    P=qaI*qbI/sI*(1+sum((piAI[z]*sum((bI**d for d in range(1,KA[z]+1)),ZERO) for z in range(2)),ZERO)+sum((piBI[z]*sum((aI**d for d in range(1,KB[z]+1)),ZERO) for z in range(2)),ZERO))
    L=(1+qaI*bI*sum((piAI[z]*sum((bI**d for d in range(KA[z])),ZERO) for z in range(2)),ZERO)+qbI*aI*sum((piBI[z]*sum((aI**d for d in range(KB[z])),ZERO) for z in range(2)),ZERO))/sI
    W=qaI*qbI/sI*(ivw0()+sum((piAI[z]*sum((bI**d*ivw('A',z,d) for d in range(1,KA[z]+1)),ZERO) for z in range(2)),ZERO)+sum((piBI[z]*sum((aI**d*ivw('B',z,d) for d in range(1,KB[z]+1)),ZERO) for z in range(2)),ZERO))
    return W/(DTI*L+TCI*P)
starI=ivrate(ka,kb)
def lower(x):return float(x.a)
def upper(x):return float(x.b)
strict={}
for j,kk in [('A',ka),('B',kb)]:
  for z in range(2):
    k=kk[z]
    if k:
      margin=ivm(j,z,k)-starI
      strict[f'{j}{z}_admitted']=math.floor(lower(margin)*1e5)/1e5-1e-5
      check(margin.a>ZERO,'interval admitted strictly positive')
    margin=starI-ivm(j,z,k+1)
    strict[f'{j}{z}_rejected']=math.floor(lower(margin)*1e5)/1e5-1e-5
    check(margin.a>ZERO,'interval rejected strictly positive')

# independent closed form for quality-unaware optimization: replace w_j,z with its label mixture.
def ivblindm(j,d):
    return (qbI*sum((piAI[z]*ivw('A',z,d) for z in range(2)),ZERO)/(DTI+qbI*TCI)
            if j=='A' else qaI*sum((piBI[z]*ivw('B',z,d) for z in range(2)),ZERO)/(DTI+qaI*TCI))
bka,bkb=common_best[1:]
blindI=ivrate([bka,bka],[bkb,bkb])
for j,k in [('A',bka),('B',bkb)]:
    if k:check((ivblindm(j,k)-blindI).a>ZERO,'blind marginal admitted')
    check((blindI-ivblindm(j,k+1)).a>ZERO,'blind marginal rejected')
check((starI-blindI).a>ZERO,'strict quality advantage')

# Figure 1: four quality-conditioned cutoffs, and best blind.
plt.rcParams.update({'font.size':10})
fig,ax=plt.subplots(figsize=(7.1,3.5))
ax.bar(['A good','A poor','B good','B poor'],ka+kb)
ax.set_ylabel('Optimal additional waiting slots')
ax.set_title('Global label-aware retention thresholds')
ax.grid(axis='y',alpha=.25);fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(FIG/f'r14_quality_cutoffs.{ext}',dpi=160)
plt.close(fig)
fig,ax=plt.subplots(figsize=(6.8,3.7))
ax.bar(['Label-blind best','Quality-aware optimum','No early reset'],[common,r,never])
ax.set_ylabel('Distillable ebits per second')
ax.set_title('Synthetic two-link renewal rate')
ax.grid(axis='y',alpha=.25);fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(FIG/f'r14_rate_comparison.{ext}',dpi=160)
plt.close(fig)
fig,ax=plt.subplots(figsize=(7.1,3.5))
for j in ['A','B']:
 for z in range(2):
  ax.plot(list(range(1,41)),[marg(j,z,d) for d in range(1,41)],label=f'{j} {labels[z]}')
ax.axhline(r,linestyle='--',label='Global optimal rate')
ax.set_ylim(bottom=0);ax.set_ylabel('Marginal ebit/s');ax.set_xlabel('Additional waiting slot index')
ax.legend(ncol=2,fontsize=8);ax.grid(alpha=.3);fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(FIG/f'r14_marginal_certificate.{ext}',dpi=160)
plt.close(fig)

result={'model':{'qA':'3/10','qB':'1/5','delta_s':'1/1000','latency_s':'1/2500','output_gamma_sinv':80,'piA':['1/2','1/2'],'piB':['13/20','7/20'],'visibilityA':['1','47/50'],'visibilityB':['1','24/25'],'gammaA_sinv':[50,450],'gammaB_sinv':[20,300]},'best_quality_policy':{'KA':ka,'KB':kb,'rate_ebit_s':r,'interval_outward':[str(starI.a),str(starI.b)]},'best_blind_policy':{'KA':bka,'KB':bkb,'rate_ebit_s':common,'interval_outward':[str(blindI.a),str(blindI.b)]},'never_reset_rate':never,'quality_gain_percent':100*(r/common-1),'strict_margins_lower_ebit_s':strict,'checks':checks,'notes':'Interval-certified marginal inequalities certify global optimization over defined history-dependent retain/discard actions, conditional on a trusted success-quality herald. All inputs synthetic.'}
with open(OUT/'r14_verified_results.json','w') as f:json.dump(result,f,indent=2)
print('PASS',checks)
