import itertools,json,math
import numpy as np
from scipy.special import erfc,erfcinv
D=json.load(open('design.json'))
ST=['XZZXI','IXZZX','XIXZZ','ZXIXZ'];I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);P={'I':I,'X':X,'Y':Y,'Z':Z}
def mat(s):
 a=np.array([[1.]])
 for c in s:a=np.kron(a,P[c])
 return a
S=[mat(s) for s in ST];proj=np.eye(32)
for s in S:proj=proj@(np.eye(32)+s)/2
v=proj[:,0];v=v/np.linalg.norm(v);vl=[v,mat('XXXXX')@v,(v+mat('XXXXX')@v)/np.sqrt(2)]
def pair(p):return (sum((c in 'XY')<<i for i,c in enumerate(p)),sum((c in 'YZ')<<i for i,c in enumerate(p)))
st=[pair(s) for s in ST]
def parity(x):return x.bit_count()%2
def syn(p):return sum(parity((p[0]&s[1])^(p[1]&s[0]))<<i for i,s in enumerate(st))
def mul(a,b):return (a[0]^b[0],a[1]^b[1])
errors=['IIIII']+[('I'*i+c+'I'*(4-i)) for i in range(5) for c in 'XYZ'];dec={syn(pair(e)):pair(e) for e in errors};assert len(dec)==16
stab={(0,0)}
for s in st:stab|={mul(s,t) for t in stab}
correctable={mul(s,pair(e)) for s in stab for e in errors}
# 6th qubit at right; move it across the line then return. Every gate acts on adjacent sites.
def route(s):
 gates=[];sw=[]
 for j in range(4,-1,-1):
  if s[j]!='I':gates.append(('CX' if s[j]=='X' else 'CZ',j+1,j))
  if j>0:gates.append(('SWAP',j,j+1));sw.append(('SWAP',j,j+1))
 return gates+sw[::-1]
routes=[route(s) for s in ST]
def apply_gate(v,g):
 kind,c,t=g;out=np.zeros_like(v)
 for j,z in enumerate(v):
  a=(j>>(5-c))&1;b=(j>>(5-t))&1;k=j;phase=1
  if kind=='CX' and a:k^=1<<(5-t)
  if kind=='CZ' and a and b:phase=-1
  if kind=='SWAP' and a!=b:k^=(1<<(5-c))|(1<<(5-t))
  out[k]+=phase*z
 return out
checks=0;errmax=0
for e in errors:
 for psi in vl:
  y=mat(e)@psi
  for i,gates in enumerate(routes):
   a=np.kron(y,np.ones(2)/np.sqrt(2))
   for g in gates:a=apply_gate(a,g)
   bit=(syn(pair(e))>>i)&1;expect=np.kron(y,np.array([1,(-1)**bit])/np.sqrt(2));er=np.linalg.norm(a-expect);assert er<1e-12;errmax=max(errmax,er);checks+=1
# Exact ideal elementary exchange decomposition (phase-sensitive).
swap=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]);G=(np.eye(4)+swap)/2+1j*(np.eye(4)-swap)/2;Sd=np.diag([1,-1j]);cz=np.diag([1,1,1,-1]);assert np.linalg.norm(np.kron(Sd,Sd)@G@np.kron(Z,I)@G@np.kron(Z,I)-cz)<1e-14;assert np.linalg.norm(G@G-swap)<1e-14
# Exact Pauli propagation at the routed Clifford-level circuit; a fault after a two-qubit gate.
def propagate(p,g):
 x,z=p;kind,c,t=g
 if kind=='CX':x^=((x>>c)&1)<<t;z^=((z>>t)&1)<<c
 if kind=='CZ':z^=(((x>>c)&1)<<t)|(((x>>t)&1)<<c)
 if kind=='SWAP':
  if ((x>>c)^(x>>t))&1:x^=(1<<c)|(1<<t)
  if ((z>>c)^(z>>t))&1:z^=(1<<c)|(1<<t)
 return x,z
malignant=0;faults=0;examples=[]
for si,route0 in enumerate(routes):
 for gi,g in enumerate(route0):
  for c,t in itertools.product('IXYZ',repeat=2):
   if c==t=='I':continue
   p=(0,0);sy=0
   for k,routek in enumerate(routes):
    for l,gate in enumerate(routek):
     p=propagate(p,gate)
     if (k,l)==(si,gi):
      z=['I']*6;z[g[1]]=c;z[g[2]]=t;p=mul(p,pair(z))
    sy|=((p[1]>>5)&1)<<k;p=(p[0]&31,p[1]&31)
   residual=mul(p,dec[sy]);faults+=1
   if residual not in correctable:
    malignant+=1
    if len(examples)<5:examples.append(dict(stabilizer=si,gate=gi,type=g,pauli=c+t,syndrome=sy,residual=residual))
# Enumerate independent equal-probability X,Y,Z errors at data sites (ideal recovery)
from fractions import Fraction as F
p=F(1,1000); logical_failure=F(0);count=0
for e in itertools.product('IXYZ',repeat=5):
 w=sum(c!='I' for c in e);r=mul(pair(e),dec[syn(pair(e))]);pr=(p/3)**w*(1-p)**(5-w);count+=1
 if r not in stab:logical_failure+=pr
# White Gaussian benchmark and redesign requirement
T=D['readout_integration_s'];noise=D['readout_noise_A_per_sqrtHz'];sigma=noise/np.sqrt(2*T);delta=D['readout_current_difference_A'];target=1e-3;delta_req=2*np.sqrt(2)*sigma*erfcinv(2*target);T_req=4*noise**2*(erfcinv(2*target)**2)/delta**2
out=dict(ideal_routed_state_checks=checks,max_state_error=errmax,clifford_entangling_locations=sum(len(r) for r in routes),swaps=sum(g[0]=='SWAP' for r in routes for g in r),controlled_paulis=sum(g[0]!='SWAP' for r in routes for g in r),sqrtSWAP_count=sum((2 if g[0]!='SWAP' else 2) for r in routes for g in r),single_clifford_location_faults=faults,malignant_faults=malignant,malignant_examples=examples,iid_patterns=count,iid_pauli_p=.001,ideal_recovery_failure=float(logical_failure),ideal_recovery_failure_fraction=str(logical_failure),readout_noise_sigma_A=float(sigma),initial_readout_error=float(.5*erfc(delta/(2*np.sqrt(2)*sigma))),target_readout_error=target,required_current_contrast_A=float(delta_req),required_integration_s=float(T_req),redesign_3nA_error=float(.5*erfc(3e-9/(2*np.sqrt(2)*sigma))),scope='ideal routed Clifford circuit, faults at abstract two-qubit Clifford locations only; no transistor or noisy compiled pulse validation')
json.dump(out,open('qec_results.json','w'),indent=2);print(json.dumps(out,indent=2))
