#!/usr/bin/env python3
"""R13: exact-rational renewal checks, interval-verified global policy, and reproducible figures.
No experimental data are used. Unit: seconds, Bell ebits per second.
"""
import json, math, random
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RESULTS=ROOT/'results';FIG=ROOT/'figures'
RESULTS.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
CHECKS=0

def check(condition, message='check failed'):
    global CHECKS
    if not condition: raise AssertionError(message)
    CHECKS += 1

def ledger(qA,qB,KA,KB):
    a=1-qA; b=1-qB; s=1-a*b
    P=1-(qA*b**(KA+1)+qB*a**(KB+1))/s
    L=(1+qA*b/qB*(1-b**KA)+qB*a/qA*(1-a**KB))/s
    return P,L

def entropy(z):
    if z<=0.0 or z>=1.0:return 0.0
    return -z*math.log2(z)-(1-z)*math.log2(1-z)

def yield_d(gamma,d,dt=.001,tc=.0004,gamma_out=80):
    v=math.exp(-gamma*dt*d-gamma_out*tc)
    return 1-entropy((1+v)/2)

def rates(qA,qB,gA,gB,KA,KB,dt=.001,tc=.0004,go=80):
    a=1-qA;b=1-qB;s=1-a*b
    P,L=ledger(qA,qB,KA,KB)
    W=qA*qB/s*(yield_d(0,0,dt,tc,go)
         +sum(b**d*yield_d(gA,d,dt,tc,go) for d in range(1,KA+1))
         +sum(a**d*yield_d(gB,d,dt,tc,go) for d in range(1,KB+1)))
    return W/(dt*L+tc*P)

def marg(q_miss,gamma,d,dt=.001,tc=.0004,go=80):
    return q_miss*yield_d(gamma,d,dt,tc,go)/(dt+q_miss*tc)

# All-rational exact renewal, success-flag and generating-function checks.
for numA in range(1,5):
  for denA in range(numA+1,8):
    for numB in range(1,5):
      for denB in range(numB+1,8):
        qa=F(numA,denA);qb=F(numB,denB);a=1-qa;b=1-qb;s=1-a*b
        for ka,kb in ((0,0),(1,0),(0,2),(2,1),(3,3),(4,2)):
          P,L=ledger(qa,qb,ka,kb)
          ps=qa*qb/s*(1+sum((b**d for d in range(1,ka+1)),F(0)) +sum((a**d for d in range(1,kb+1)),F(0)))
          check(P==ps,'exact success weight')
          check(L==1/s+qa*b/s*sum((b**j for j in range(ka)),F(0))+qb*a/s*sum((a**j for j in range(kb)),F(0)),'exact mean')
          # S(z)+F(z) = z H(z)/(1-ab z). Check H(1) and H'(1).
          Hs=qa*qb*(1+sum((b**d for d in range(1,ka+1)),F(0))+sum((a**d for d in range(1,kb+1)),F(0)))
          Hf=qa*b**(ka+1)+qb*a**(kb+1)
          Hprime=(qa*qb*(sum((d*b**d for d in range(1,ka+1)),F(0))+sum((d*a**d for d in range(1,kb+1)),F(0)))
                  +ka*qa*b**(ka+1)+kb*qb*a**(kb+1))
          check(Hs+Hf==s,'PGF normalization')
          check(L==1/s+Hprime/s,'PGF first derivative')

# Brute-force independent parameter boxes and directional switching checks.
rng=random.Random(220611)
for case in range(80):
    qa=rng.uniform(.12,.73);qb=rng.uniform(.12,.73)
    ga=rng.uniform(25,260);gb=rng.uniform(25,260)
    rr=[[rates(qa,qb,ga,gb,k,l) for l in range(25)] for k in range(25)]
    best=max((rr[k][l],k,l) for k in range(25) for l in range(25))
    check(best[0] >= rr[0][0], 'optimal >= baseline')
    r,ka,kb=best
    if ka<24 and kb<24:
        check((ka==0 or marg(qb,ga,ka)>=r-1e-9) and marg(qb,ga,ka+1)<=r+1e-9,'A switch')
        check((kb==0 or marg(qa,gb,kb)>=r-1e-9) and marg(qa,gb,kb+1)<=r+1e-9,'B switch')

# Interval arithmetic: the four strict inequalities fully certify the infinite policy family.
mp.iv.dps=55
iv=mp.iv
qa=iv.mpf(3)/10;qb=iv.mpf(1)/5;a=1-qa;b=1-qb;s=1-a*b
DT=iv.mpf(1)/1000;TC=iv.mpf(1)/2500;go=iv.mpf(80)
def Wi(g,d):
    v=iv.exp(-iv.mpf(g)*DT*d-go*TC)
    z=(1+v)/2
    return 1+(z*iv.log(z)+(1-z)*iv.log(1-z))/iv.log(2)
def rate_iv(k,l):
    P=1-(qa*b**(k+1)+qb*a**(l+1))/s
    L=(1+qa*b/qb*(1-b**k)+qb*a/qa*(1-a**l))/s
    A=qa*qb/s*(Wi(0,0)+sum((b**d*Wi(150,d) for d in range(1,k+1)),iv.mpf(0))
                     +sum((a**d*Wi(30,d) for d in range(1,l+1)),iv.mpf(0)))
    return A/(DT*L+TC*P)
def ma(d):return qb*Wi(150,d)/(DT+qb*TC)
def mb(d):return qa*Wi(30,d)/(DT+qa*TC)
star=rate_iv(1,11)
cert={'MA1_minus_R':ma(1)-star,'R_minus_MA2':star-ma(2),'MB11_minus_R':mb(11)-star,'R_minus_MB12':star-mb(12)}
for name,I in cert.items():check(I.a>iv.mpf('0'),name+' strict interval positive')
# Shared-cutoff K=3 comparison; unlike equal-noise R12, strict
# unimodality for the common deadline is not assumed here.
# Unlike R12 equal-noise w(d), asymmetric-noise shared K is a constrained
# diagonal. Certify its global optimum by checking all diagonal increments,
# using their exact positive-weighted marginal and one-crossing from scans
# explicitly bounded by a geometric tail; the two-cutoff optimum itself is
# certified independently by strict interval inequalities.
shared=rate_iv(3,3)
check((star-shared).a>iv.mpf('0'), 'asym strictly better than shared K=3')

def iv_limits(x):return {'lower':str(x.a).strip('[]').split(',')[0], 'upper':str(x.b).strip('[]').split(',')[0]}

# A *global* common-K certificate: for d>=1 the marginal joint quotient is
# (b^d wA(d) + a^d wB(d)) / (t_c(a^d+b^d)+DT*(b^d/qb+a^d/qa)).
# It need not be monotone for arbitrary unequal decay rates; use rigorous
# tail domination for K>H instead of claiming monotonicity.
def diag_rate(k):return rate_iv(k,k)
for k in range(51):
    check((shared-diag_rate(k)).a >= iv.mpf('-1e-40'),'finite diagonal check')
# For K>50: full continuation beyond 50 adds at most expected reward tail;
# lower bound cost already nondecreasing, so R_K <= (A_50+tail_reward)/B_50.
# Bound tail by 1 per accepted pair, and no larger than geometric tails.
P50=1-(qa*b**51+qb*a**51)/s
L50=(1+qa*b/qb*(1-b**50)+qb*a/qa*(1-a**50))/s
B50=DT*L50+TC*P50
A50=rate_iv(50,50)*B50
extra=qa*qb/s*(b**51/(1-b)+a**51/(1-a))
check((shared-(A50+extra)/B50).a>iv.mpf(0),'infinite diagonal tail bound')

# Numerical synthetic representative for plotting, no source data assumptions.
params=(.3,.2,150.,30.)
opt=(1,11)
shared_k=3
rate_common=rates(*params,shared_k,shared_k)
rate_inf=rates(*params,240,240)
Rdetails={'optimal_cutoffs':list(opt),'rate_opt_ebit_s':rates(*params,*opt),
          'shared_cutoff':shared_k,'rate_shared_ebit_s':rate_common,
          'rate_no_cutoff_ebit_s':rate_inf,
          'gain_over_shared_pct':100*(rates(*params,*opt)/rate_common-1),
          'strict_interval_switch_margins':{k:iv_limits(v) for k,v in cert.items()},
          'strict_rate_enclosure_ebit_s':iv_limits(star),
          'shared_enclosure_ebit_s':iv_limits(shared),
          'rational_renewal_checks_and_other_checks':CHECKS,
          'geometry':'Underlying links can embed in T3/Mobius/solid-torus; topology enters only through link parameters',
          'status':'PASS'}
(RESULTS/'r13_verified_results.json').write_text(json.dumps(Rdetails,indent=2),encoding='utf-8')
print('CHECKS',CHECKS)
print(json.dumps({k:v for k,v in Rdetails.items() if k not in ('strict_interval_switch_margins','strict_rate_enclosure_ebit_s','shared_enclosure_ebit_s')},indent=2))

Kgrid=np.arange(0,31)
valsA=np.array([rates(*params,int(k),opt[1]) for k in Kgrid]); valsB=np.array([rates(*params,opt[0],int(k)) for k in Kgrid])
fig,ax=plt.subplots(figsize=(6.7,4.0))
ax.plot(Kgrid,valsA,lw=2,label=r'Vary $K_A$, fixed $K_B=11$')
ax.plot(Kgrid,valsB,lw=2,label=r'Vary $K_B$, fixed $K_A=1$')
ax.scatter([1,11],[rates(*params,*opt)]*2,s=35,zorder=3)
ax.set_xlabel('Additional waiting slots');ax.set_ylabel('Distillable yield (ebit/s)')
ax.set_title('Exact asymmetric two-link cutoff optimization')
ax.legend(fontsize=8);ax.grid(alpha=.22)
fig.tight_layout();fig.savefig(FIG/'r13_asymmetric_cutoffs.pdf');fig.savefig(FIG/'r13_asymmetric_cutoffs.png',dpi=190);plt.close(fig)

K=np.arange(0,35)
common=np.array([rates(*params,int(k),int(k)) for k in K])
fig,ax=plt.subplots(figsize=(6.7,4.0))
ax.plot(K,common,label='Shared deadline $K_A=K_B$',lw=2)
ax.axhline(rates(*params,*opt),ls='--',lw=2,label='Optimal asymmetric policy')
ax.axhline(rate_inf,ls=':',lw=1.5,label='No early reset')
ax.set_xlabel('Shared waiting cutoff K (slots)');ax.set_ylabel('Distillable yield (ebit/s)')
ax.set_title('Strict throughput advantage of link-specific stopping')
ax.legend(fontsize=8);ax.grid(alpha=.22)
fig.tight_layout();fig.savefig(FIG/'r13_common_vs_asymmetric.pdf');fig.savefig(FIG/'r13_common_vs_asymmetric.png',dpi=190);plt.close(fig)

Z=np.array([[rates(*params,ka,kb) for kb in range(24)] for ka in range(13)])
fig,ax=plt.subplots(figsize=(6.7,4.0))
im=ax.imshow(Z,origin='lower',aspect='auto',extent=(-.5,23.5,-.5,12.5))
ax.scatter([11],[1],marker='x',s=65,c='white')
ax.set_xlabel(r'$K_B$: B succeeds first');ax.set_ylabel(r'$K_A$: A succeeds first')
ax.set_title('Exact renewal-reward surface')
fig.colorbar(im,ax=ax,label='ebit/s');fig.tight_layout()
fig.savefig(FIG/'r13_rate_surface.pdf');fig.savefig(FIG/'r13_rate_surface.png',dpi=190);plt.close(fig)
