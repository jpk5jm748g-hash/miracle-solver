"""R26-R29 independent numerical and exact-rational checks; no external data."""
from pathlib import Path
from itertools import product
import json, math
import numpy as np
import scipy.linalg as la
from scipy.special import xlogy, zeta
from scipy.optimize import minimize_scalar
import sympy as sy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; FIG=ROOT/'figures'; RES=ROOT/'results'
checks=0; residuals=[]
def ck(ok):
 global checks
 assert bool(ok)
 checks+=1
def close(a,b,tol=1e-10):
 err=float(np.max(np.abs(np.asarray(a)-np.asarray(b)))); ck(err<tol); residuals.append(err)
def h(x):
 x=np.clip(x,0,1); return -(xlogy(x,x)+xlogy(1-x,1-x))/np.log(2)
def ent(a):
 a=np.maximum(np.real(a),0); return float(-np.sum(xlogy(a,a))/np.log(2))
def maxi(f):
 # Numerical illustration only, not global-optimization certificate.
 x=np.linspace(0,1,601); y=np.array([f(t) for t in x]); i=int(np.argmax(y));
 if i==0 or i==len(x)-1:return float(y[i])
 sol=minimize_scalar(lambda t:-f(t),bounds=(x[i-1],x[i+1]),method='bounded'); return max(float(y[i]),float(-sol.fun))
# R26: full three-qubit noncommuting GKSL dynamics. Exact Pauli Taylor coefficients.
I=sy.eye(2); X=sy.Matrix([[0,1],[1,0]]); Y=sy.Matrix([[0,-sy.I],[sy.I,0]]); Z=sy.diag(1,-1); ps=[X,Y,Z]
k=sy.kronecker_product; H=k(X,X,I)+k(I,Z,X); zs=[k(Z,I,I),k(I,Z,I),k(I,I,Z)]; om=k((I+Y)/2,(I+Z)/2)
def adj(A): return sy.I*(H*A-A*H)+sy.Rational(1,5)*sum((z*A*z-A for z in zs),sy.zeros(8))
def mat(A):return np.array(A,dtype=complex)
T=[]; As=[k(I,I,B) for B in ps]; ins=[k(P/2,om) for P in ps]
for n in range(17):
 T.append(sy.Matrix([[(A*P).trace().expand().simplify() for P in ins] for A in As])); As=[adj(A).expand() for A in As]
ck(T[0]==sy.zeros(3)); ck(T[1]==sy.zeros(3)); ck(T[2]==sy.Matrix([[0,0,0],[-4,0,0],[0,0,0]]))
# Taylor matrix at t=1/4: rank one, rational upper bound on remainder.
t=sy.Rational(1,4); B=sy.Rational(26,5); poly=sum((T[j]*t**j/sy.factorial(j) for j in range(len(T))),sy.zeros(3));
ck(poly[:,1:]==sy.zeros(3,2)); tail=(B*t)**17/sy.factorial(17)/(1-B*t/18)
# Rational enclosure for vector norm, by squared endpoint tests.
v2=(poly[:,0].T*poly[:,0])[0]; scale=10**12; low=math.isqrt(int(sy.floor(v2*scale**2))); L=sy.Rational(low,scale)-tail; U=sy.Rational(low+1,scale)+tail
ck(sy.Rational(low,scale)**2<=v2<sy.Rational(low+1,scale)**2)
# Schrödinger vectorization independent from Heisenberg Taylor recurrence.
HH=mat(H); eye=np.eye(8); gen=-1j*(np.kron(eye,HH)-np.kron(HH.T,eye))
for z in zs:zz=mat(z);gen+=.2*(np.kron(zz.conj(),zz)-np.eye(64))
obs=[mat(k(I,I,B)) for B in ps]; inp=[mat(P) for P in ins]
def Tnum(t):
 E=la.expm(gen*t); return np.array([[np.trace(A@(E@P.reshape(-1,order='F')).reshape(8,8,order='F')).real for P in inp] for A in obs])
snum=la.svdvals(Tnum(.25))[0];ck(float(L)<=snum<=float(U));close(Tnum(.25),mat(poly).real,1e-10)
# R27: explicit 1D speed brackets. Verify two-edge integral and drift partial sums.
from scipy.integrate import quad
br=[]
for alpha in [3.1,3.5,4.,5.,6.]:
 a=1.; b=2.**(-alpha); ml=(2*a+b)/(a+b)**2; q=quad(lambda u: np.exp(-(a+b)*u)*(1+a*u),0,np.inf)[0];close(ml,q)
 upper=float((zeta(alpha-2,1)+zeta(alpha-1,1))/2); lower=2/ml;ck(1<lower<=upper)
 n=np.arange(1,20001,dtype=float);partial=np.sum(n*(n+1)/2*n**(-alpha));ck(partial<upper)
 br.append([alpha,lower,upper])
# R28: verify actual multirail channel from independent Kraus products.
def kraus(p,z):return [np.diag([1,np.sqrt(p)*z]),np.diag([0,np.sqrt(p*(1-z*z))]),np.array([[0,np.sqrt(1-p)],[0,0]])]
def rail(p,z,d):
 lam=np.r_[(1+(d-1)*z*z)/d,np.full(d-1,(1-z*z)/d)]; return ((2*p-1)*np.log2(d)-p*ent(lam))/d
for d in [2,3,4]:
 for p,z in [(0.6,.8),(.8,.9),(.95,.7),(1.,1.),(.2,.3)]:
  ks=kraus(p,z); idx=[1<<j for j in range(d)]; V=np.eye(2**d)[:,idx]; K=[]
  for jj in product(range(3),repeat=d):
   A=np.ones((1,1));
   for j in jj:A=np.kron(A,ks[j]);
   K.append(A@V)
  for i in range(d):
   for j in range(d):
    R=np.outer(np.eye(d)[:,i],np.eye(d)[:,j]); out=sum(A@R@A.T.conj() for A in K); goal=p*(1 if i==j else z*z)*np.outer(V[:,i],V[:,j]);goal[0,0]+=(1-p)*(i==j);close(out,goal)
  # Entropies of receiver and joint reference-output for maximally mixed rail input.
  vec=[A.reshape(-1,order='F')/np.sqrt(d) for A in K]; joint=sum(np.outer(v,v.conj()) for v in vec); out=sum(A@A.conj().T/d for A in K)
  close((ent(la.eigvalsh(out))-ent(la.eigvalsh(joint)))/d,rail(p,z,d),1e-9)
def rep(p,z,n,u):
 b=1-u+u*(1-p)**n; e=1-u+u*p**n
 th=(1+np.sqrt(max(0,1-4*u*(1-u)*p**n*(1-z**(2*n))/e**2)))/2
 return (e*(h(u*p**n/e)-h(th))-b*h(u*(1-p)**n/b))/n
def ext(p,z,u):
 q=1-u+p*u; th=(1+np.sqrt(max(0,1-4*(1-u)*p*u*(1-z*z)/q**2)))/2
 return q*(h(p*u/q)-h(th))
# Independent Stinespring check of flagged extension and explicit degrading operation.
for p,z in [(0.6,.8),(.8,.9),(.95,.7),(.2,.3)]:
 V=np.zeros((3,3,2)); V[0,0,0]=1; V[1,0,1]=np.sqrt(p)*z; V[1,1,1]=np.sqrt(p*(1-z*z));V[2,2,1]=np.sqrt(1-p)
 v=np.array([z,np.sqrt(1-z*z),0]); env=[np.diag([1,0,0]),np.outer(v,v),np.diag([0,0,1])]
 for u in [.03,.25,.5,.9]:
  for theta in [0.,.4,1.1]:
   b=np.sqrt(u*(1-u))*.9*np.exp(1j*theta); rho=np.array([[1-u,b],[b.conjugate(),u]]); A=np.einsum('abi,ij,cdj->abcd',V,rho,V.conj()); out=np.einsum('abcb->ac',A); comp=np.einsum('abad->bd',A); deg=sum(out[j,j]*env[j] for j in range(3));close(comp,deg); merged=np.array([[out[0,0]+out[2,2],out[0,1]],[out[1,0],out[1,1]]]);close(merged,sum(K@rho@K.conj().T for K in kraus(p,z)))
  rho=np.diag([1-u,u]);A=np.einsum('abi,ij,cdj->abcd',V,rho,V.conj());close(ent(la.eigvalsh(np.einsum('abcb->ac',A)))-ent(la.eigvalsh(np.einsum('abad->bd',A))),ext(p,z,u))
# R29 stationary Markov phase memory: exact probability normalization and entropy identity.
F=sy.Rational; a=F(1,10); b=F(1,5); pi=[b/(a+b),a/(a+b)]; P=sy.Matrix([[1-a,a],[b,1-b]]); hr=float(pi[0])*h(float(a))+float(pi[1])*h(float(b));
for n in range(1,10):
 probs=[]
 for bits in product([0,1],repeat=n):probs.append(pi[bits[0]]*sy.prod(P[i,j] for i,j in zip(bits,bits[1:])))
 ck(sum(probs)==1);close(ent([float(x) for x in probs]),h(float(pi[1]))+(n-1)*hr)
# Exogenous observed Markov environment, correlated unconditionally across links and slots.
q=[[F(4,5),F(3,5)],[F(1,5),F(1,10)]]; mu=[[F(2,5),F(9,10)],[F(7,10),F(3,10)]]; modes=sy.Matrix([[F(9,10),F(1,10)],[F(1,5),F(4,5)]]); states=list(product(range(2),range(3))); N=len(states)
def acts(s):return [a for a in range(4) if a&s==a]
def row(st,a):
 m,s=st; rates=[mu[m][i] if a&(1<<i) else q[m][i] for i in range(2)]; raw=[sy.prod(rates[i] if k&(1<<i) else 1-rates[i] for i in range(2)) for k in range(4)]; r=raw[3];raw[0]+=r
 return [raw[s2]*modes[m,m2] for m2,s2 in states],r
pol=[s&sum((1<<i) for i in range(2) if mu[m][i]>=q[m][i]) for m,s in states]; pp=sy.Matrix([row(st,a)[0] for st,a in zip(states,pol)]); rr=sy.Matrix([row(st,a)[1] for st,a in zip(states,pol)]);
M=sy.eye(N)-pp; A=M.row_join(sy.ones(N,1));A=A.col_join(sy.Matrix([[1]+[0]*N])); sol=A.inv()*rr.col_join(sy.zeros(1,1)); bias=sol[:N]; g=sol[N]; residual=[]
for idx,st in enumerate(states):
 for a in acts(st[1]):
  rrow,r=row(st,a); ck(sum(rrow)==1); slack=g+bias[idx]-r-sum(x*y for x,y in zip(rrow,bias));ck(slack>=0);residual.append([list(st),a,str(slack)])
 for a in [pol[idx]]:
  rrow,r=row(st,a);ck(g+bias[idx]==r+sum(x*y for x,y in zip(rrow,bias)))
# DP span contraction minorization with common reset state (mode 0, empty).
eps=min(row(st,a)[0][0] for st in states for a in acts(st[1]));ck(eps>0)
# finite-horizon DP with exact model as float, lower/upper Bellman residual.
def bell(u):return np.array([max(float(r)+np.dot(np.array(pr,dtype=float),u) for pr,r in [row(st,a) for a in acts(st[1])]) for st in states])
u=np.zeros(N); spans=[]
for kstep in range(60):
 w=bell(u);delta=w-u;ck(delta.min()-1e-12<=float(g)<=delta.max()+1e-12);spans.append(float(np.ptp(delta)));u=w-w[0]
# Figures and quantitative bounds. Sampled optimizations are labeled numerical.
pscan=.8; zz=np.linspace(.5,1,81); lbs=[]; upp=[]; flags=[]; ads=maxi(lambda u:h(pscan*u)-h((1-pscan)*u))
for z in zz:
 lbs.append(max(0,*[maxi(lambda u,n=n:rep(pscan,z,n,u)) for n in [1,2,3]],*[rail(pscan,z,d) for d in [2,3,4,5]]));flags.append(maxi(lambda u:ext(pscan,z,u)));upp.append(min(ads,1-h((1-z)/2),flags[-1]));ck(lbs[-1]<=upp[-1]+1e-8)
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.plot(zz,lbs,label='Achievable block rates');ax.plot(zz,upp,label='Converse (minimum)');ax.plot(zz,flags,':',label='Jump-flag extension');ax.axvline(np.sqrt((1-pscan)/pscan),color='gray',ls='--',label='Zero-capacity threshold');ax.set(xlabel='Conditional phase coherence z',ylabel='qubits / physical use',title='Mixed damping/dephasing, p=0.8');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'r29_capacity_bounds.pdf');fig.savefig(FIG/'r29_capacity_bounds.png',dpi=160);plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.plot([a for a,l,u in br],[l for a,l,u in br],'o-',label='Constructive lower');ax.plot([a for a,l,u in br],[u for a,l,u in br],'s-',label='Frontier drift upper');ax.set(xlabel='Power-law exponent alpha',ylabel='sites / time (nu=1)',title='One-dimensional Poisson signalling speed');ax.legend();fig.tight_layout();fig.savefig(FIG/'r29_long_range.pdf');fig.savefig(FIG/'r29_long_range.png',dpi=160);plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.semilogy(range(len(spans)),np.maximum(spans,1e-17));ax.set(xlabel='Relative value iteration',ylabel='Upper minus lower residual',title='Observed Markov-memory policy certificate');fig.tight_layout();fig.savefig(FIG/'r29_markov_policy.pdf');fig.savefig(FIG/'r29_markov_policy.png',dpi=160);plt.close(fig)
ex_p=.8;ex_z=.8; ex={'p':ex_p,'z':ex_z,'repetition_1_to_3':[maxi(lambda u,n=n:rep(ex_p,ex_z,n,u)) for n in [1,2,3]],'rails_2_to_5':[rail(ex_p,ex_z,d) for d in [2,3,4,5]],'jump_flag_upper':maxi(lambda u:ext(ex_p,ex_z,u)),'AD_upper':ads,'dephasing_upper':float(1-h((1-ex_z)/2))}
res={'checks':checks,'maximum_direct_float_residual':max(residuals),'R26':{'Taylor_first_order':2,'leading_coefficient':2,'t':'1/4','interval':[float(L),float(U)],'interval_rational':[str(L),str(U)],'tail':float(tail),'direct':float(snum)},'R27':{'speed_brackets':br},'R28':ex,'R29':{'phase_entropy_rate':float(hr),'phase_capacity':float(1-hr),'policy':pol,'reward_per_slot':str(g),'reward_float':float(g),'bias':[str(x) for x in bias],'minorization':str(eps),'all_action_slack':residual}}
(RES/'r29_verified_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
