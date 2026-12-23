#!/usr/bin/env python3
"""R09 exact-formula numerical cross-checks and figures; no hidden inputs."""
from pathlib import Path
from fractions import Fraction as F
import itertools, json, math
import numpy as np
from scipy.special import roots_hermitenorm
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
FDIR=ROOT/'figures'; RDIR=ROOT/'results'
FDIR.mkdir(exist_ok=True); RDIR.mkdir(exist_ok=True)
rg=np.random.default_rng(20261119)
checks=0; maxerr=0.
def ck(err, tol=2.e-12):
 global checks,maxerr
 err=float(np.max(np.abs(np.asarray(err))))
 if not np.isfinite(err) or err>tol: raise AssertionError((err,tol))
 maxerr=max(maxerr,err);checks+=1

def N(p,c,rho):
 out=rho.copy().astype(complex)
 out[1,1]=p*rho[1,1];out[0,1]=c*rho[0,1]
 out[1,0]=np.conj(c)*rho[1,0];out[0,0]=rho[0,0]+(1-p)*rho[1,1]
 return out

def kraus(p,c):
 return [np.diag([1, np.conj(c)]),np.array([[0,0],[0,np.sqrt(max(p-abs(c)**2,0))]],complex),
         np.array([[0,np.sqrt(max(1-p,0))],[0,0]],complex)]

def choi(p,c):
 phi=np.array([1,0,0,1],complex)/np.sqrt(2)
 return sum(np.kron(np.eye(2),k)@np.outer(phi,phi.conj())@np.kron(np.eye(2),k.conj().T) for k in kraus(p,c))

# Finite-channel checks, including phase-covariant complex amplitudes.
for m in range(1,9):
 for rep in range(110):
  ps=rg.uniform(.15,1,size=m)
  zs=ps*rg.uniform(0.,1,size=m)
  cs=np.sqrt(zs)*np.exp(1j*rg.uniform(-np.pi,np.pi,size=m))
  x=rg.normal(size=2)+1j*rg.normal(size=2);x/=np.linalg.norm(x)
  rho=np.outer(x,x.conj()); out=rho.copy()
  for p,c in zip(ps,cs):out=N(p,c,out)
  P=float(np.prod(ps));C=np.prod(cs)
  ck(out-N(P,C,rho)); ck(np.array([np.trace(out).real-1, min(np.linalg.eigvalsh(choi(P,C)))]).clip(max=0))
  ck(sum(k.conj().T@k for k in kraus(P,C))-np.eye(2))

# Rational certificates: a link positive yet a pair nonpositive.
p=F(4,5);z=F(3,5)
assert p+z>1 and p*p+z*z==1
p=F(9,10);z=F(4,5)
assert p**4+z**4==F(10657,10000) and p**5+z**5==F(91817,100000)

# Correlated Gaussian characteristic, in 2-D Gaussian quadrature.
nodes,weights=roots_hermitenorm(24); weights=weights/np.sqrt(2*np.pi)
for m in (2,3):
 for rep in range(50):
  sig=rg.uniform(0,.75,size=m)
  raw=rg.normal(size=(m,m)); cov=np.diag(sig)@(raw@raw.T)@np.diag(sig)
  totalvar=np.ones(m)@cov@np.ones(m)
  # Sum of jointly Gaussian vector is scalar Gaussian of that variance.
  numer=np.sum(weights*np.exp(1j*np.sqrt(totalvar)*nodes))
  exact=np.exp(-totalvar/2)
  ck(numer-exact,2e-11)
  # Extremal variance bounds from Gram representation.
  lengths=np.sqrt(np.diag(cov));S=np.sum(lengths)
  lower=max(0.,2*max(lengths)-S)**2
  ck(max(lower-totalvar, totalvar-S*S,0),1e-11)

# Nontrivial exact upper/lower PSD Gram constructions: 2 phases, equal sigma.
v=.25
for sign,target in [(-1,0),(1,1)]:
 cov=v*np.array([[1,sign],[sign,1]],float)
 ck(np.linalg.eigvalsh(cov).clip(max=0))
 ck(np.ones(2)@cov@np.ones(2)-target)
assert F(2,3)*2>1 and F(2,3)*(1+math.exp(-1))<1

# Exact Pareto route solver vs exhaustive all simple routes on random 6-vertex graphs.
def paths(graph,s,t,used):
 if s==t:
  yield [],F(1),F(1)
  return
 for e,p,z in graph[s]:
  if e in used:continue
  for path,P,Z in paths(graph,e,t,used|{e}): yield [e]+path,P*p,Z*z

def pareto(labels):
 return [(route,P,Z) for i,(route,P,Z) in enumerate(labels) if not any(
  j!=i and P2>=P and Z2>=Z and (P2>P or Z2>Z) for j,(r2,P2,Z2) in enumerate(labels))]

for rep in range(150):
 g={i:[] for i in range(6)}
 for i in range(6):
  for j in range(6):
   if i!=j and (rg.uniform()<.46 or j==i+1):
    p=F(int(rg.integers(80,100)),100)
    z=p*F(int(rg.integers(55,100)),100)
    g[i].append((j,p,z))
 lab=list(paths(g,0,5,{0}))
 if not lab:continue
 pf=pareto(lab)
 fullmax=max(P+Z-1 for _,P,Z in lab)
 ck(float(fullmax-max(P+Z-1 for _,P,Z in pf)))
 # explicit pairwise dominance check for nondominated set
 for i,(r,P,Z) in enumerate(pf):
  assert not any(P2>=P and Z2>=Z and (P2>P or Z2>Z) for _,P2,Z2 in pf)

# Exact entropy and Choi spectrum matches R09 eigenvalue expressions.
def entropy(vals):
 a=np.asarray(vals,float);a=a[a>1e-15];return -float(np.sum(a*np.log2(a)))
def ea(q,p,z):
 discr=max((1-(1+p)*q)**2+4*z*q*(1-q),0)
 lplus=(1-(1-p)*q+math.sqrt(discr))/2
 lminus=(1-(1-p)*q-math.sqrt(discr))/2
 lzero=(1-p)*q
 return entropy([q,1-q])+entropy([p*q,1-p*q])-entropy([lplus,lminus,lzero])
for rep in range(600):
 p=float(rg.uniform(0,1));z=float(p*rg.uniform(0,1))
 q=float(rg.uniform(.001,.999));c=math.sqrt(z)
 phi=np.array([math.sqrt(1-q),0,0,math.sqrt(q)],complex)
 joint=sum(np.kron(np.eye(2),k)@np.outer(phi,phi.conj())@np.kron(np.eye(2),k.conj().T) for k in kraus(p,c))
 rhoB=N(p,c,np.diag([1-q,q]).astype(complex))
 direct=entropy([q,1-q])+entropy(np.linalg.eigvalsh(rhoB))-entropy(np.linalg.eigvalsh(joint))
 ck(ea(q,p,z)-direct)
# Important limiting tests.
for p,z,target in [(1,1,2),(1,0,1),(0,0,0)]:
 result= -minimize_scalar(lambda q: -ea(q,p,z),bounds=(.000001,.999999),method='bounded').fun
 ck(result-target,2e-6)

# Figure 1: exact Gaussian envelope.
S=np.linspace(0,2.,301); worst=np.log1p(np.exp(-S*S)); best=np.log(2)*np.ones_like(S)
fig,ax=plt.subplots(figsize=(7.2,4.0));ax.plot(S,worst,label=r'$K_\mathrm{all}=\ln(1+e^{-S^2})$')
ax.plot(S,best,linestyle='--',label=r'$K_\mathrm{exists}=\ln 2$ (equal variances)')
ax.set(xlabel='Total marginal phase standard deviation S',ylabel='Loss exponent K threshold',title='Exact covariance robustness envelopes');ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FDIR/'r09_gaussian_envelopes.pdf');fig.savefig(FDIR/'r09_gaussian_envelopes.png',dpi=170);plt.close(fig)

# Figure 2: exact rational routes.
fig,ax=plt.subplots(figsize=(6.8,3.9))
vals=[float(F(3,4)+F(1,5)),float(F(99,100)**2+F(49,50)**2)]
ax.bar(['1-hop shortcut','2-hop high-quality route'],vals)
ax.axhline(1,linestyle='--',color='black',linewidth=1,label='Zero/positive capacity boundary')
for i,v in enumerate(vals):ax.text(i,v+.025,f'{v:.4f}',ha='center')
ax.set(ylim=(0,2.16),ylabel=r'$P+|C|^2$',title='Shortest geometric route is not always capacity-positive');ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FDIR/'r09_route_comparison.pdf');fig.savefig(FDIR/'r09_route_comparison.png',dpi=170);plt.close(fig)

# Figure 3: entanglement-assisted classical capacity vs unassisted Q-positive region
pgrid=np.linspace(.01,1,140)
fig,ax=plt.subplots(figsize=(7,4.2))
for a in (.0,.4,.8):
 values=[]
 for p in pgrid:
  z=a*p
  res=minimize_scalar(lambda q:-ea(q,p,z),bounds=(1e-7,1-1e-7),method='bounded',options={'xatol':1e-10})
  values.append(max(0.,-res.fun))
 ax.plot(pgrid,values,label=fr'$|c|^2={a:.1f}p$')
ax.set(xlabel='Survival probability p',ylabel='Entanglement-assisted classical capacity (bits/use)',title='Distinct operational capacity with pre-shared entanglement')
ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FDIR/'r09_EA_capacity.pdf');fig.savefig(FDIR/'r09_EA_capacity.png',dpi=170);plt.close(fig)

summary={'status':'PASS','individual_checks':checks,'max_float_residual':maxerr,
 'exact_rational_hop_boundary':['(4/5)^2+(3/5)^2=1','(9/10)^4+(4/5)^4=10657/10000>1','(9/10)^5+(4/5)^5=91817/100000<1'],
 'covariance_exact_extremes':{'variances':[.25,.25],'minimum':0,'maximum':1},
 'capacity_sign_exact_example':{'survival':'2/3','perfectly_anticorrelated':'4/3>1','perfectly_correlated':'2(1+e^{-1})/3<1 because e>2'},
 'figures':['r09_gaussian_envelopes','r09_route_comparison','r09_EA_capacity']}
(RDIR/'r09_verification.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
(RDIR/'r09_verification.txt').write_text(f"R09 PASS: {checks} checks, max absolute numerical residual {maxerr:.5e}\n",encoding='utf-8')
print((RDIR/'r09_verification.txt').read_text())
