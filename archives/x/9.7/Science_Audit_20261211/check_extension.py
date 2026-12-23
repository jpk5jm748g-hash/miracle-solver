"""Numerical cross-checks, not a proof or hardware simulation."""
import math,json,numpy as np
from scipy.special import mathieu_a,mathieu_b
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(20261211)
max_e=0.; min_gap=1.
for d in (2,4,8):
 for _ in range(30):
  K=rng.normal(size=(d,d,d))+1j*rng.normal(size=(d,d,d))
  S=sum(k.conj().T@k for k in K); v,U=np.linalg.eigh(S); inv=(U*(v**(-.5)))@U.conj().T; K=K@inv
  assert np.linalg.norm(sum(k.conj().T@k for k in K)-np.eye(d))<1e-10
  q=np.mean([abs(K[s,s,s])**2 for s in range(d)])
  T=np.zeros((d,d,d))
  for a in range(d):
   for s in range(d):
    for t in range(d):
     for u in range(d): T[t,u,s]+=abs(K[t^a,u^a,s^a])**2/d
  target=np.zeros_like(T)
  for s in range(d):target[s,s,s]=1
  err=np.max(abs(np.sum(abs(T-target),axis=(0,1))-2*(1-q)));max_e=max(max_e,float(err));assert err<1e-10
  assert np.max(abs(T.sum(axis=(0,1))-1))<1e-10
  for _ in range(3):
   psi=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d));psi/=np.linalg.norm(psi)
   rho=np.array([np.outer(x,x.conj()) for x in psi]);out=np.einsum('tus,sij->tuij',T-target,rho)
   dist=np.sum(abs(np.linalg.eigvalsh(out)));assert dist<=2*(1-q)+1e-10
   min_gap=min(min_gap,float(2*(1-q)-dist))
mathieu=[]
for c in (0,.25,.5,.6,.8,.9):
 E=[]
 for alpha in (0,.5):
  def e(l):return (mathieu_a(0,-2*l) if alpha==0 else min(mathieu_a(1,-2*l),mathieu_b(1,-2*l)))/4
  v=minimize_scalar(lambda l:-(e(l)+l*c),bounds=(0,200),method='bounded',options={'xatol':1e-11});E.append(max(e(0),-v.fun))
 mathieu.append({'coherence':c,'periodic_absolute':float(E[0]),'twisted_absolute':float(E[1]),'twisted_excess':float(E[1]-.25)})
old_eps=2*(.01**2/(8*64))-(.01**2/(8*64))**2
result=dict(random_seed=20261211,random_instruments=90,maximum_identity_discrepancy=max_e,minimum_entangled_probe_slack=min_gap,raw_original_sufficient_total=64*math.ceil(math.log(.05/64)/math.log1p(-old_eps)),symmetrized_arbitrary_output_sufficient=math.ceil(math.log(.05)/math.log1p(-.000025)),symmetrized_rank_one_output_sufficient=math.ceil(math.log(.05)/math.log1p(-.005)),mathieu_numeric=mathieu,hardware_certified=False)
print(json.dumps(result,indent=2))
