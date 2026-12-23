"""Independent R31 regression: local dynamics, ring geometry, charge hops, Gibbs lower bound.
Finite examples test algebra; they do not establish a thermodynamic photon phase.
"""
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from qsi_core import Diamond, PRIM, DELTA, OFF
rng=np.random.default_rng(3101)
out={}
# Exact period-two ice witness and disjoint hexagon copies.
seed=0x35aa3335; seed_seq=(0,7,5,20,23,1); d2=Diamond(2)
assert d2.is_ice(seed) and sum(1<<e for e in seed_seq) in d2.flippable(seed)
lifted=[]; cell=np.zeros(3,dtype=int)
for k,e in enumerate(seed_seq):
 col=d2.edges[e][3]; off=np.array(OFF[col])
 if k%2:cell=cell+off; lifted.append((tuple(cell),col))
 else:lifted.append((tuple(cell),col));cell=cell-off
assert np.all(cell==0)
geom=[]; charges=[]
for L in (4,6,8):
 d=Diamond(L); hxs=d.contractible_hexagons(); ns=len(d.edges)
 assert len(hxs)==ns
 incidence=np.zeros(ns,dtype=int)
 for seq,mask in hxs: incidence[list(seq)]+=1
 assert np.all(incidence==6)
 idx={(e[2],e[3]):i for i,e in enumerate(d.edges)}
 s=sum(1<<i for i,e in enumerate(d.edges) if (seed >> (4*d2.Ai[tuple(x%2 for x in e[2])]+e[3]))&1)
 assert d.is_ice(s)
 lookup={m for _,m in hxs}; used=set(); count=0
 for r in itertools.product(range(0,L,2),repeat=3):
  seq=[idx[(tuple((r[k]+cell[k])%L for k in range(3)),col)] for cell,col in lifted]
  assert not used.intersection(seq) and sum(1<<e for e in seq) in lookup
  assert all(((s>>seq[i])^(s>>seq[(i+1)%6]))&1 for i in range(6))
  used.update(seq);count+=1
 assert count==L**3//8
 geom.append(dict(L=L,hexagons=len(hxs),disjoint_witnesses=count))
 # Alternating two-colour cycle, starting on A_0, edge colour 0 then 1.
 s0=d.uniform_ice(plus=(0,2)); cur=0; seq=[]
 for k in range(2*L):
  col=k%2; nxt,e=next((j,e) for j,e in d.adj[cur] if d.edges[e][3]==col)
  seq.append(e); cur=nxt
 assert cur==0 and len(set(seq))==2*L
 # Segment lengths 1..2L-1, moves by two edges at a time; all energy-preserving swaps touch a defect.
 def q(s):return np.array([sum(s>>i&1 for i in block)-2 for block in d.tetra])
 def energy(x):return int(x@x)//2
 for k in range(1,2*L):
  st=s0 ^ sum(1<<i for i in seq[:k]); z=q(st); assert energy(z)==1
  active=d.active_swaps(st); deg=0
  for m in active:
   a=m&-m; es=[a.bit_length()-1,(m^a).bit_length()-1]
   if not any(z[t] for e in es for t in d.edges[e][:2]):continue
   if energy(q(st^m))==1:deg+=1
  assert deg<=24
  if k+2<2*L:
   m=(1<<seq[k])|(1<<seq[k+1]); assert m in active and energy(q(st^m))==1
  charges.append(dict(L=L,length=k,hops=deg))
out['geometry']=geom;out['charge_paths']=charges
# Four hexagon types; exact area direction and small-q transverse form bound.
axes=np.array([DELTA-(PRIM[a-1] if a else 0) for a in range(4)]);axes/=np.linalg.norm(axes[0]); patterns=[]
for a,b,c in itertools.combinations(range(4),3):
  cols=[a,b,c,a,b,c]; signs=np.array([1,-1,1,-1,1,-1]); v=np.vstack([np.zeros(3),np.cumsum(axes[cols]*signs[:,None],axis=0)])
  assert np.linalg.norm(v[-1])<1e-14
  area=np.cross(v[:-1],v[1:]).sum(0)/2; missing=6-a-b-c
  assert abs(np.linalg.norm(area)-4/np.sqrt(3))<1e-14 and abs(abs(area@axes[missing])-np.linalg.norm(area))<1e-14
  patterns.append((axes[cols]*signs[:,None],(v[:-1]+v[1:])/2))
ratios=[]
for _ in range(1000):
 q=rng.normal(size=3);q=q/np.linalg.norm(q)*rng.uniform(.0001,.1);p=rng.normal(size=3);p-=q*(p@q)/(q@q);p/=np.linalg.norm(p)
 w=sum(abs(np.exp(1j*(mid@q))@(vec@p))**2 for vec,mid in patterns)
 ratios.append(w/(q@q)); assert ratios[-1]>=16/9-1e-10
out['ring_form_factor']={'samples':len(ratios),'min_ratio':min(ratios),'proved_lower_ratio':16/9,'ratios':ratios}
# Small periodic chain analog: exact dynamics / Gibbs lower bound.
def kronlocal(n,i,A):
 v=np.ones((1,1),complex)
 for k in range(n):v=np.kron(v,A if k==i else np.eye(2))
 return v
sz=np.diag([.5,-.5]); sp=np.array([[0,1],[0,0]]); sm=sp.T
rows=[]; thermal=[]
for n in (4,5,6):
 Z=[kronlocal(n,i,sz) for i in range(n)]; P=[kronlocal(n,i,sp) for i in range(n)]
 hterms=[]; rterms=[]
 for i in range(n):
  j=(i+1)%n; C=P[i]@P[j].conj().T; hterms.append(.7*Z[i]@Z[j]-.23*(C+C.conj().T));rterms.append(.013*rng.normal()*(C+C.conj().T))
 H=sum(hterms);R=sum(rterms);A=Z[0];ev,V=eigh(H);er,W=eigh(H+R)
 def evolve(e,v,t):return (v*np.exp(1j*t*e))@v.conj().T
 J=4*max(np.linalg.norm(h,2) for h in hterms);r=2*max(np.linalg.norm(h,2) for h in rterms)
 for t in (.05,.2,.6,1.):
  u=evolve(ev,V,t);v=evolve(er,W,t);err=np.linalg.norm(u@A@u.conj().T-v@A@v.conj().T,2);bound=min(1.,r*np.expm1(2*J*t)/(2*J))
  assert err<=bound+1e-12;rows.append(dict(n=n,t=t,error=float(err),bound=float(bound)))
 X=[0,1,n-1];rest=[i for i in range(n) if i not in X];perm=X+rest
 Vloc=sum(hterms[i] for i in range(n) if i in X or (i+1)%n in X);vloc=np.linalg.norm(Vloc,2)
 for beta in (0.,.5,2.,5.):
  w=np.exp(-beta*(ev-ev[0]));rho=(V*(w/w.sum()))@V.conj().T
  resh=rho.reshape([2]*2*n).transpose(perm+[i+n for i in perm]).reshape(8,2**len(rest),8,2**len(rest));red=np.einsum('abcb->ac',resh);mine=float(eigh(red,eigvals_only=True)[0]);lo=math.exp(-2*beta*vloc)/8
  assert mine>=lo-1e-12
  C=H@A-A@H;D=H@C-C@H;mu2=float(np.trace(rho@C.conj().T@C).real);mu4=float(np.trace(rho@D.conj().T@D).real)
  assert mu2>=math.exp(-2*beta*vloc)*np.trace(C.conj().T@C).real/(2**n)-1e-12
  thermal.append(dict(n=n,beta=beta,min_eig=mine,lower=lo,mu2=mu2,mu4=mu4))
out['local_dynamics_chain']=rows;out['gibbs_chain']=thermal
# Independent six-spin integer grading: finite normal-form comparison.
n=6; z=np.array([sum((((s>>i)&1)+((s>>((i+1)%n))&1)-1)**2 for i in range(n))//2 for s in range(2**n)],float)
N=np.diag(z); T0=np.zeros_like(N)
for s in range(2**n):
 for i in range(n):
  j=(i+1)%n
  if ((s>>i)^(s>>j))&1:T0[s^(1<<i)^(1<<j),s]=-1
DIF=z[:,None]-z[None,:]
def avg(x):return x*(DIF==0)
def inv(x):return np.divide(x,DIF,out=np.zeros_like(x),where=DIF!=0)
def br(x,y):return x@y-y@x
S1=inv(T0); F2=br(S1,T0)+br(S1,br(S1,N))/2; S2=inv(F2)
F3=br(S2,T0)+(br(S1,br(S2,N))+br(S2,br(S1,N))+br(S1,br(S1,T0)))/2+br(S1,br(S1,br(S1,N)))/6; S3=inv(F3)
normal=[]
for l in (.02,.01,.005):
 S=l*S1+l*l*S2+l**3*S3; h=N+l*T0; D=l*avg(T0)+l*l*avg(F2)+l**3*avg(F3);K=N+D; W=expm(S); hp=W@h@W.T; R=hp-K
 # For this finite test, take the whole support as one interaction term; actual Duhamel residual gives a sharper independent check.
 assert np.linalg.norm(br(N,D),2)<1e-12
 A=kronlocal(n,0,sz);a=np.linalg.norm(A,2);r=np.linalg.norm(R,2)
 for t in (.2,.5,1.):
  X=expm(1j*t*hp); Y=expm(1j*t*K); err=np.linalg.norm(X@A@X.conj().T-Y@A@Y.conj().T,2)
  assert err<=2*a*r*t+1e-12
  normal.append(dict(lam=l,t=t,remainder=r,local_error=float(err),global_duhamel_bound=float(2*a*r*t)))
out['normal_form_cycle']=normal
# Actual L=2 ring ground-state moments are independent finite regressions, not proof for L>=4.
states=d2.ice_enumerate();adj=d2.ring_graph(states); rr=[];cc=[]
for i,ns in enumerate(adj):rr.extend([i]*len(ns));cc.extend(ns)
H=csr_matrix((-np.ones(len(rr)),(rr,cc)),shape=(len(states),len(states)));v,w=eigsh(H,k=1,which='SA',tol=1e-12);psi=w[:,0];assert abs(v[0]+8)<1e-9
q=np.linalg.solve(PRIM,np.array([np.pi,0.,0.]));p=np.cross(q,np.array([1.,0,0]));p/=np.linalg.norm(p)
F=np.array([[s>>i&1 for i in range(32)] for s in states])-.5;A=F@(np.exp(1j*(d2.rxyz@q))*(d2.axes@p))/np.sqrt(32);u=A*psi;from scipy.sparse import eye
T=H-v[0]*eye(len(states),format="csr");vals=[float(np.vdot(u,u).real)]
for k in range(1,4):
 u=T@u; vals.append(float(np.vdot(A*psi,u).real))
out['ring_L2']={'ground':float(v[0]),'moments_m0_to_m3':vals}
Path('data/interfaces_R31_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: geometry',len(geom),'charge paths',len(charges),'form factors',len(ratios),'dynamics',len(rows),'Gibbs',len(thermal),'normal form',len(normal),'L2 ring moments',vals)
