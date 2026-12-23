#!/usr/bin/env python3
"""R11: exact two-link renewal memory-limited repeater rate and independent checks.
All model parameters are dimensionless unless delta is assigned seconds.
"""
import json, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT/'figures'; OUT=ROOT/'results'
FIG.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)
checks=0
max_err=0.

def assertclose(a,b,tol=3.e-11,track=True):
 global checks,max_err
 err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
 if track: max_err=max(max_err,err)
 assert err<tol, (a,b,err)
 checks+=1

def geom_law(qa,qb,d):
 ra=1-qa;rb=1-qb; q=qa+qb-qa*qb
 if d==0: return qa*qb/q
 return qa*qb*(ra**d+rb**d)/q

def meanmax(qa,qb):
 q=qa+qb-qa*qb
 return 1/qa+1/qb-1/q

def moment(qa,qb,z):
 ra,rb=1-qa,1-qb
 return qa*qb/(qa+qb-qa*qb)*(1+ra*z/(1-ra*z)+rb*z/(1-rb*z))

def h2(x):
 x=float(x)
 if x<=0 or x>=1:return 0.
 return -x*math.log2(x)-(1-x)*math.log2(1-x)

def ebits(v):
 return 1-h2((1+v)/2)

def rate(qa,qb,Delta,Gamma,t_comm=0,Gamma_out=0,w=None,accuracy=2e-14):
 # Nonnegative tail upper bound = P(D > dmax).
 ra=1-qa;rb=1-qb; q=qa+qb-qa*qb
 def tail(N): return (qb*ra**(N+1)+qa*rb**(N+1))/q
 N=0
 while tail(N)>accuracy and N<100000: N+=1
 if w is not None: N=min(N,w)
 mu=0.
 for d in range(N+1):
  mu+=geom_law(qa,qb,d)*ebits(math.exp(-Gamma*Delta*d-Gamma_out*t_comm))
 return mu/(Delta*meanmax(qa,qb)+t_comm),mu,N,tail(N)

# exact probability mass and exact moment identity for a large set of rational parameters
for qa in (0.1,0.2,0.4,0.65,0.9,1.0):
 for qb in (0.12,0.33,0.7,1.):
  assertclose(sum(geom_law(qa,qb,d) for d in range(801)),1,3e-12)
  for z in (0,.1,.3,.5,.9,1.):
   assertclose(sum(geom_law(qa,qb,d)*z**d for d in range(801)),moment(qa,qb,z),3e-12)
  # direct double sum over independent T_a and T_b
  if qa>=.2 and qb>=.33:
   P=0.;Em=0.
   for i in range(1,251):
    for j in range(1,251):
     p=qa*qb*((1-qa)**(i-1))*((1-qb)**(j-1))
     P+=p; Em+=max(i,j)*p
   assertclose(P,1,2e-11)
   assertclose(Em,meanmax(qa,qb),2e-9)

# Explicit Bell swapping in the full 4-qubit Hilbert space
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1,-1]).astype(complex)
ket0=np.array([1.,0]);ket1=np.array([0.,1])
phi=(np.kron(ket0,ket0)+np.kron(ket1,ket1))/math.sqrt(2)
psi=(np.kron(ket0,ket1)+np.kron(ket1,ket0))/math.sqrt(2)
state=lambda a:np.outer(a,a.conj())
E=np.kron(phi,phi)
rho=state(E)
Zrelay=np.kron(np.kron(np.kron(I,Z),I),I)
for v in (0,0.13,0.5,0.9,1):
 noisy=(1+v)/2*rho+(1-v)/2*(Zrelay@rho@Zrelay)
 out=np.zeros((4,4),complex)
 for b,U in ((phi,I),((np.kron(ket0,ket0)-np.kron(ket1,ket1))/math.sqrt(2),Z),(psi,X),((np.kron(ket0,ket1)-np.kron(ket1,ket0))/math.sqrt(2),X@Z)):
  K=np.zeros((4,16),complex)
  for a in range(2):
   for m in range(2):
    for n in range(2):
     for bb in range(2):
      K[2*a+bb,8*a+4*m+2*n+bb]=b[2*m+n].conjugate()
  unnorm=K@noisy@K.conj().T
  UB=np.kron(I,U)
  out+=UB@unnorm@UB.conj().T
 expected=(1+v)/2*state(phi)+(1-v)/2*state((np.kron(ket0,ket0)-np.kron(ket1,ket1))/math.sqrt(2))
 assertclose(out,expected,1e-14)

# Hashing coefficient rigorous bounds and geometric tail (numerical cross-check)
for v in np.linspace(0,1,201):
 c=ebits(v)
 assert c+1e-13 >= v*v/(2*math.log(2))
 assert c <= v*v+1e-13
 checks+=2

# Monte Carlo check with fixed seed and statistical threshold: independent sampling
rng=np.random.default_rng(20261120)
qa,qb=.2,.3
na,nb=rng.geometric(qa,size=200000),rng.geometric(qb,size=200000)
D=np.abs(na-nb); M=np.maximum(na,nb)
assertclose(np.mean(D==0),geom_law(qa,qb,0),0.006,track=False)
assertclose(M.mean(),meanmax(qa,qb),0.05,track=False)
for s in (.1,.3,1.):
 assertclose(np.mean(np.exp(-s*D)),moment(qa,qb,math.exp(-s)),.006,track=False)

# Certified probability tail truncated sum (not formal interval arithmetic)
for qa,qb in ((.2,.2),(.2,.35),(.5,.7),(.8,.8)):
 for s in (.05,.2,.5,1.0):
  exactE=sum(geom_law(qa,qb,d)*ebits(math.exp(-s*d)) for d in range(500))
  rr,mu,N,tail=rate(qa,qb,1.,s)
  assertclose(mu,exactE,2e-12)
  assertclose(rr,exactE/meanmax(qa,qb),2e-12)
  assert tail<2e-14

# independent exact rational cases for the geometric waiting distribution
from fractions import Fraction
for q1,q2 in [(Fraction(1,5),Fraction(3,10)),(Fraction(1,2),Fraction(1,3)),(Fraction(3,5),Fraction(3,5))]:
 Q=q1+q2-q1*q2
 p0=q1*q2/Q
 em=1/q1+1/q2-1/Q
 assertclose(geom_law(float(q1),float(q2),0),float(p0))
 assertclose(meanmax(float(q1),float(q2)),float(em))

# Data and figures
params=[]
for q in (.1,.2,.4,.8):
 for s in (0,.05,.1,.2,.5,1,3):
  r,mu,N,tail=rate(q,q,1e-3,s/1e-3)
  params.append({'q':q,'gamma_delta':s,'ebit_per_cycle':mu,'rate_per_second':r,'series_truncation':N,'tail_upper':tail})

q=.2;Delta=1e-3
xs=np.linspace(0,1.5,75)
ys=[]; lb=[];ub=[]
for s in xs:
 rr,mu,_,_=rate(q,q,Delta,s/Delta)
 ys.append(rr)
 # lower & upper of c(V) using second moments
 m2=moment(q,q,math.exp(-2*s))
 denom=Delta*meanmax(q,q)
 lb.append(m2/(2*math.log(2)*denom))
 ub.append(m2/denom)
plt.figure(figsize=(6.5,4.2))
plt.plot(xs,ys,label='Exact renewal-distillation rate',linewidth=2)
plt.plot(xs,lb,ls='--',label='Certified lower bound')
plt.plot(xs,ub,ls=':',label='Certified upper bound')
plt.xlabel('Memory dephasing per slot, $\\Gamma\\Delta$')
plt.ylabel('Delivered ebits per second')
plt.title('Two-link quantum repeater: exact rate and bounds')
plt.legend(fontsize=8);plt.grid(alpha=.25);plt.tight_layout()
plt.savefig(FIG/'r11_exact_rate.pdf');plt.savefig(FIG/'r11_exact_rate.png',dpi=180);plt.close()

for q in (.1,.2,.5):
 ds=np.arange(0,21)
 plt.semilogy(ds,[geom_law(q,q,int(d)) for d in ds],marker='o',ms=3,label=f'q={q}')
plt.xlabel('Absolute successful-slot mismatch $D$')
plt.ylabel('$\\Pr(D=d)$')
plt.title('Exact geometric waiting-time difference distribution')
plt.legend();plt.grid(alpha=.3);plt.tight_layout()
plt.savefig(FIG/'r11_waiting_law.pdf');plt.savefig(FIG/'r11_waiting_law.png',dpi=180);plt.close()

q=.2; s=.25
ws=np.arange(0,31)
full=rate(q,q,Delta,s/Delta)[0]
ratios=[rate(q,q,Delta,s/Delta,w=int(w))[0]/full for w in ws]
plt.figure(figsize=(6.2,4))
plt.plot(ws,ratios,'o-',ms=3,label='Acceptance window $D\\leq w$')
plt.axhline(1,linestyle='--',color='gray',label='Unrestricted acceptance')
plt.xlabel('Retained waiting mismatch cutoff $w$ (slots)');plt.ylabel('Fraction of exact achievable rate')
plt.title('Postselection reduces yield at unchanged cycle duration')
plt.grid(alpha=.25);plt.legend();plt.tight_layout()
plt.savefig(FIG/'r11_cutoff.pdf');plt.savefig(FIG/'r11_cutoff.png',dpi=180);plt.close()

# flagged vs unflagged: convexity demonstration
qs=np.linspace(.02,.95,80)
Yf=[];Yu=[]
for q in qs:
 R,mu,_,_=rate(q,q,1.,.4)
 Yf.append(mu)
 Yu.append(ebits(moment(q,q,math.exp(-.4))))
plt.figure(figsize=(6.3,4.1))
plt.plot(qs,Yf,label='Heralded waiting-time flag: $\\mathrm{E}[c(V_D)]$',linewidth=2)
plt.plot(qs,Yu,label='Discard flag: $c(\\mathrm{E}[V_D])$',linestyle='--')
plt.xlabel('Per-link heralded success probability $q$')
plt.ylabel('Distillable ebits per completed cycle')
plt.title('Side information preserves distillable entanglement')
plt.grid(alpha=.25);plt.legend(fontsize=8);plt.tight_layout()
plt.savefig(FIG/'r11_flagging.pdf');plt.savefig(FIG/'r11_flagging.png',dpi=180);plt.close()

# Summary and machine checks
r,mu,N,tail=rate(.2,.2,.001,200.,.0004,80.)
summary={
 'status':'PASS', 'checks':checks, 'max_direct_residual':max_err,
 'reference_case':{'q1':.2,'q2':.2,'delta_seconds':.001,'Gamma_per_sec':200.,'t_comm_sec':.0004,'Gamma_out_per_sec':80.,'mean_attempt_slots':meanmax(.2,.2),'mean_cycle_seconds':.001*meanmax(.2,.2)+.0004,'E_distillable_ebits_per_cycle':mu,'delivered_ebits_per_second':r,'truncated_d':N,'omitted_probability_upper_bound':tail},
 'unlimited_storage_baseline_rate_q0.2_hz':1/(.001*meanmax(.2,.2)),
 'prior_art':'Memory scheduling and decoherence in quantum repeater chains are known; contribution is a transparent exact two-link operational specialization with certified sums.'
}
(OUT/'r11_memory_rate_verification.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
(OUT/'r11_memory_rate_verification.txt').write_text('\n'.join(f'{k}: {v}' for k,v in summary.items()),encoding='utf8')
(OUT/'r11_rate_table.csv').write_text('q,gamma_delta,ebit_per_cycle,rate_per_second,series_truncation,tail_upper\n'+'\n'.join(','.join(str(row[k]) for k in ('q','gamma_delta','ebit_per_cycle','rate_per_second','series_truncation','tail_upper')) for row in params),encoding='utf8')
print('R11 PASS',json.dumps(summary,ensure_ascii=False))
