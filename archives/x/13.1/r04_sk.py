import numpy as np
from scipy.spatial import cKDTree
import time
G=np.array([[.6,0,.8,0],[.6,0,-.8,0],[.6,0,0,.8],[.6,0,0,-.8]])
def mul(a,b):
 w=a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1)
 v=a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
 return np.concatenate([w[...,None],v],axis=-1)
def inv(a):return a*np.array([1,-1,-1,-1])
def invert(w):return [x^1 for x in w[::-1]]
def rot_between(u,v):
 dot=np.clip(u@v,-1,1)
 if dot<-1+1e-12:
  a=np.cross(u,[1,0,0] if abs(u[0])<.9 else [0,1,0]);a/=np.linalg.norm(a);return np.r_[0.,a]
 q=np.r_[1+dot,np.cross(u,v)];return q/np.linalg.norm(q)
def decomp(d):
 d=d/np.linalg.norm(d);sin_half=np.linalg.norm(d-np.array([1.,0,0,0]))/2
 s=np.sqrt(sin_half); c=np.sqrt(max(0,1-s*s));v=np.array([c,s,0,0]);w=np.array([c,0,s,0]);q=mul(mul(mul(v,w),inv(v)),inv(w))
 if np.linalg.norm(d[1:])<1e-15:return np.array([1.,0,0,0]),np.array([1.,0,0,0])
 r=rot_between(q[1:]/np.linalg.norm(q[1:]),d[1:]/np.linalg.norm(d[1:]));return mul(mul(r,v),inv(r)),mul(mul(r,w),inv(r))
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
from r04_full_walk import circuit,gates,expi
from r04_field import sqrt_up
P=Path(__file__).parent
S=10**20
Gint=[(3,0,4,0),(3,0,-4,0),(3,0,0,4),(3,0,0,-4)]
def make_net():
 # This is a proposal library, NOT a rigorously established covering net.
 n=400000; L=22;rng=np.random.default_rng(45);words=np.zeros((n,L),dtype=np.uint8);words[:,0]=rng.integers(0,4,n);q=G[words[:,0]]
 for j in range(1,L):
  a=rng.integers(0,3,n);forbid=words[:,j-1]^1;a+=a>=forbid;words[:,j]=a;q=mul(q,G[a])
 return cKDTree(q),q,words

def sk(u,k,net):
 tree,q,words=net
 if k==0:
  d,i=tree.query(u);return q[i],list(map(int,words[i]))
 a,w=sk(u,k-1,net);d=mul(u,inv(a));v,b=decomp(d);v1,wv=sk(v,k-1,net);b1,wb=sk(b,k-1,net)
 ans=mul(mul(mul(mul(v1,b1),inv(v1)),inv(b1)),a);return ans,wv+wb+invert(wv)+invert(wb)+w

def reduceword(w):
 out=[]
 for j in w:
  if out and (out[-1]^1)==j:out.pop()
  else:out.append(j)
 return out

def exact_word_bound(w,name,theta):
 # q product in algebraic order; circuit executes the word in reverse.
 a,b,c,d=S,0,0,0
 for j in w:
  e,f,g,h=Gint[j]
  a,b,c,d=((a*e-b*f-c*g-d*h)//5,(a*f+b*e+c*h-d*g)//5,(a*g-b*h+c*e+d*f)//5,(a*h+b*g-c*f+d*e)//5)
 (cs,sn),err=expi(theta/2)
 v=[cs,F(0),sn if name=='ry' else F(0),sn if name=='rz' else F(0)]
 q=[F(x,S) for x in (a,b,c,d)]
 # Right multiplication by a unit quaternion preserves Euclidean norm.
 # Each floor costs at most 2/S in Euclidean norm, no amplification.
 return sqrt_up(sum((x-y)**2 for x,y in zip(v,q)))+F(2*len(w),S)+err

def main():
 row=json.loads((P/'gqsp_results.json').read_text())['rows'][-1];base,_=circuit(row)
 freq=Counter((g[0],abs(g[2])) for g in gates if g[0] in ('ry','rz'))
 net=make_net();rows=[];totalerr=F(0);totalg=0
 for (name,theta),cnt in sorted(freq.items()):
  u=np.array([np.cos(float(theta)/2),0,np.sin(float(theta)/2) if name=='ry' else 0,np.sin(float(theta)/2) if name=='rz' else 0])
  for level in range(6):
   _,word=sk(u,level,net);word=reduceword(word);bound=exact_word_bound(word,name,theta)
   if bound<=F(1,10**6):break
  else:raise RuntimeError((name,theta,float(bound)))
  totalerr+=cnt*bound;totalg+=cnt*len(word)
  rows.append({'axis':name,'angle':str(theta),'uses':cnt,'word':''.join(str(j) for j in word),'length':len(word),'depth':level,'certified_error_upper':str(sqrt_up(bound**2))})
  print(name,str(theta),cnt,len(word),float(bound),flush=True)
 G=len(gates)-sum(freq.values())+totalg;err=base+totalerr
 assert err<F(1,1000)
 out={'alphabet':{'0':'Y*','1':'Y* inverse','2':'Z* inverse','3':'Z*'},'algebraic_word_order':'rightmost executes first; negative angles invert the word','fixed_alphabet_other_gates':['H','X','Z','T','Tdg','CX'],'parameterized_gates_replaced':sum(freq.values()),'unique_positive_angle_axis_pairs':len(rows),'rotation_word_gates':totalg,'total_gates':G,'additional_error_upper':str(sqrt_up(totalerr**2)),'total_vector_error_upper':str(sqrt_up(err**2)),'total_vector_error_decimal':float(err),'qubits':11,'rows':rows,'scope':'all 102 rotations replaced by finite rational alphabet; exact word acceptance; sampled proposal library and recursive commutator search are not a global covering proof or an optimal compiler'}
 (P/'r04_sk_words.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='rows'})
if __name__=='__main__':main()
