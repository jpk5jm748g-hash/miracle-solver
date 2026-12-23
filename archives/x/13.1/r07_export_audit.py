"""Independent syntax / routing / sampled statevector diagnostic. Not a hardware run.
Proof of the complete streams uses the exact R06 algebra, verified Walsh phases and bridge maps.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import re,json
import numpy as np
from scipy.linalg import expm
P=Path(__file__).parent
contact=json.loads((P/'r07_contact.json').read_text());wick=json.loads((P/'r07_wick.json').read_text());old=json.loads((P/'r06_contact.json').read_text())
def parse(name,n,width=0):
 lines=(P/name).read_text().splitlines();assert lines[:3]==['OPENQASM 3.0;','include "stdgates.inc";',f'qubit[{n}] q;'];seq=[]
 for line in lines[3:]:
  m=re.fullmatch(r'cx q\[(\d+)\], q\[(\d+)\];',line)
  if m:
   a,b=map(int,m.groups());assert 0<=a<n and 0<=b<n and a!=b
   if width:assert abs(a%width-b%width)+abs(a//width-b//width)==1
   seq.append(('cx',a,b));continue
  m=re.fullmatch(r'(rx|rz)\((-?\d+)\.0/(\d+)\.0\) q\[(\d+)\];',line)
  if m:
   assert int(m[3])>0 and int(m[4])<n;seq.append((m[1],int(m[4]),F(int(m[2]),int(m[3]))));continue
  m=re.fullmatch(r'(h|x|t|tdg) q\[(\d+)\];',line);assert m and int(m[2])<n;seq.append((m[1],int(m[2])))
 return seq

def sim(seq,n,ix):
 d=1<<n;ix=np.array(ix,dtype=int);ind=np.arange(d);a0=[ind[(ind>>q)&1==0] for q in range(n)];a1=[a^(1<<q) for q,a in enumerate(a0)];V=np.zeros((d,len(ix)),complex);V[ix,np.arange(len(ix))]=1
 for op,q,*rest in seq:
  if op=='cx':
   target=rest[0];a=ind[((ind>>q)&1==1)&((ind>>target)&1==0)];b=a^(1<<target);V[a],V[b]=V[b].copy(),V[a].copy();continue
  if op=='rz':t=float(rest[0])/2;V[a0[q]]*=np.exp(-1j*t);V[a1[q]]*=np.exp(1j*t);continue
  if op in ('t','tdg'):V[a1[q]]*=np.exp((1 if op=='t' else -1)*1j*np.pi/4);continue
  u=V[a0[q]].copy();v=V[a1[q]].copy()
  if op=='x':V[a0[q]],V[a1[q]]=v,u
  elif op=='h':V[a0[q]],V[a1[q]]=(u+v)/np.sqrt(2),(u-v)/np.sqrt(2)
  elif op=='rx':t=float(rest[0])/2;V[a0[q]]=np.cos(t)*u-1j*np.sin(t)*v;V[a1[q]]=np.cos(t)*v-1j*np.sin(t)*u
  else:raise ValueError(op)
 return V
D=np.array([k*k for k in range(-old['N'],old['N']+2)]);d=len(D);t=float(F(old['T']));c=float(F(old['coefficient']));phase=np.exp(-1j*t*D/2);U=phase[:,None]*(np.eye(d)+(np.exp(-1j*t*c*d)-1)*np.ones((d,d))/d)*phase[None,:]
cols=[0,1,31,63,64,95,127];out={}
for name,n,width,place,G in [('contact_r07.qasm',13,0,list(range(13)),277),('contact_grid_r07.qasm',14,7,contact['placement'],611)]:
 seq=parse(name,n,width);assert len(seq)==G
 ids=[sum(((i>>b)&1)<<place[b] for b in range(7)) for i in range(d)];V=sim(seq,n,[ids[j] for j in cols]);A=V[ids];target=U[:,cols];p=np.vdot(target,A);p=p/abs(p);er=float(np.linalg.norm(A-p*target,2));leak=float(np.linalg.norm(np.delete(V,ids,axis=0),2));assert er<1e-12 and leak<1e-12
 out[name]={'gates':G,'qubits':n,'sampled_columns':cols,'common_phase_removed_operator_error':er,'sampled_workspace_leakage_norm':leak,'counts':dict(Counter(g[0] for g in seq))}
seq=parse('wick_local_r07.qasm',1);assert len(seq)==3;V=sim(seq,1,[0,1]);a=float(F(wick['matrix_rational'][0][1]));b=float(F(wick['matrix_rational'][1][1]));t=float(F(wick['T']));D=np.diag([1,np.exp(-.5j*t*b)]);target=D@expm(-1j*t*a*np.array([[0,1],[1,0]]))@D;p=np.vdot(target,V);p/=abs(p);er=float(np.linalg.norm(V-p*target,2));assert er<1e-12
out['wick_local_r07.qasm']={'gates':3,'qubits':1,'all_columns':True,'common_phase_removed_operator_error':er}
out['scope']='Exact syntax and adjacency checks, floating-point sampled statevector comparisons; not interval simulation or hardware.'
(P/'r07_export_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
