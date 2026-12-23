"""Certified finite ring optimum: integer matrix arithmetic, no floating bounds.
The reported certificate concerns the specified Lie/ABA/BAB families and
worst-case per-gate half-diamond noise, including the zero-noise case.
"""
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json, numpy as np
from exact_certificate import ring,comm,multiply
D=16; S=10**16; M=40
I=np.eye(D,dtype=object); Z=np.zeros((D,D),dtype=object)
# Real integer matrices encode A and B in units of 1/20.
A=np.diag([9*sum((1 if j!=3 else -1)*(1-2*((x>>(3-j))&1))*(1-2*((x>>(3-((j+1)%4)))&1)) for j in range(4)) for x in range(D)]).astype(object)
B=Z.copy()
for x in range(D):
 for j in range(4): B[x^(1<<(3-j)),x]=14
# Fixed point complex matrices; associated error always bounds operator norm.
ROUND=F(2*D,S)
def prod(x,y):
 a,b=x; c,d=y
 return (a@c-b@d,a@d+b@c)
def adj(x): return (x[0].T,-x[1].T)
def fixed(x): return tuple(a//S for a in x)
def up(q,scale=10**25):return F((q.numerator*scale+q.denominator-1)//q.denominator,scale)
def add_err(e,f):return up(e+f+e*f+ROUND)
def expcert(H,den):
 # Compute exact Taylor matrix for exp(-i H/den) with common denominator.
 denall=den**M*factorial(M); re=Z.copy(); im=Z.copy(); power=I.copy()
 for j in range(M+1):
  coeff=den**(M-j)*(factorial(M)//factorial(j)); q=power*coeff
  if j%4==0:re+=q
  elif j%4==1:im-=q
  elif j%4==2:re-=q
  else:im+=q
  power=power@H
 L=F(max(sum(abs(int(v)) for v in row) for row in H),den)
 return ((re*S//denall,im*S//denall), up(L**(M+1)/factorial(M+1)+ROUND))
def combine(a,b):return fixed(prod(a[0],b[0])),add_err(a[1],b[1])
def approx(name,r):
 a=expcert(A,20*r);b=expcert(B,20*r)
 if name=='Lie': q=combine(a,b)
 elif name=='ABA':
  h=expcert(A,40*r);q=combine(combine(h,b),h)
 else:
  h=expcert(B,40*r);q=combine(combine(h,a),h)
 p=((I*S,Z.copy()),F(0))
 for _ in range(r):p=combine(p,q)
 return p
def ceil_sqrt_scaled(q,scale=10**12):
 a=q.numerator*scale**2; b=q.denominator
 x=isqrt(a//b)
 return F(x+(x*x*b<a),scale)
def overlap_upper(U,V,witness):
 # unrounded product with denominator S^2; Choi or normalized two-basis vector.
 R=prod(adj(U[0]),V[0]);den=S*S
 if witness=='Choi': a,b=[sum(int(x[i,i]) for i in range(D)) for x in R];den*=D
 else: a,b=[sum(int(x[i,j]) for i in (0,3) for j in (0,3)) for x in R];den*=2
 return up(ceil_sqrt_scaled(F(a*a+b*b,den*den))+U[1]+V[1]+U[1]*V[1],10**12)
def diff_upper(U,V):
 X=tuple(a-b for a,b in zip(U[0],V[0])); Q=prod(adj(X),X)
 # Bound lambda_max(Q/S^2)^p by absolute row sums of Q^p; p=8.
 p=1
 for _ in range(3):Q=prod(Q,Q);p*=2
 row=max(sum(abs(int(a))+abs(int(b)) for a,b in zip(x,y)) for x,y in zip(*Q)); val=F(row,S**(2*p))
 # rational binary search for upper 2p-th root
 lo=0;hi=10**12
 while F(hi,10**12)**(2*p)<val:hi*=2
 while lo<hi:
  mid=(lo+hi)//2
  if F(mid,10**12)**(2*p)>=val:hi=mid
  else:lo=mid+1
 return up(F(lo,10**12)+U[1]+V[1],10**12)
def clean(x):return {k:v for k,v in x.items() if v!=(0,0)}
def minus(a,b,c): # a-c*b
 return clean({k:tuple(a.get(k,(F(0),F(0)))[i]-c*b.get(k,(F(0),F(0)))[i] for i in range(2)) for k in a.keys()|b.keys()})
def spectrum_check():
 a,b=ring(-1);c=comm(a,b); rows=[]
 for name,h,s in [('i[A,B]',{k:(-v[1],v[0]) for k,v in c.items()},F(63,25)),('[A,[A,B]]',comm(a,c),F(567,125)),('[B,[A,B]]',comm(b,c),F(882,125))]:
  h2=multiply(h,h);h3=multiply(h2,h);h5=multiply(h3,h2)
  test=minus(minus(h5,h3,F(3,2)*s*s),h,-s**4/2)
  assert not test
  assert minus(h3,h,s*s/2)
  rows.append({'operator':name,'exact_norm':str(s),'annihilator':'x(x^2-s^2)(x^2-s^2/2)'})
 return rows
def main():
 U=expcert(A+B,20);eps=F(1,100);eta=F(1,10**6); rows=[]
 for name,extra in [('Lie',0),('ABA',12),('BAB',4)]:
  for r in range(1,(99-extra)//16+1):
   V=approx(name,r); witness='pair(0,3)' if name=='BAB' and r==5 else 'Choi'; c=overlap_upper(U,V,witness)
   assert c*c<1-eps*eps,(name,r,float(c))
   rows.append({'family':name,'r':r,'gates':16*r+extra,'witness':witness,'overlap_upper':str(c),'distance_lower_squared':str(1-c*c),'distance_lower_approx':float(1-c*c)**.5})
 V=approx('BAB',6); err=diff_upper(U,V);total=err+100*eta
 assert total<eps,(float(err),float(total))
 data={'method':'exact integer Taylor polynomial, fixed-point rounding, Hermitian matrix power upper bound, pure-state/Choi overlap lower witnesses','scale':S,'degree':M,'spectral_identities':spectrum_check(),'excluded':rows,'winner':{'family':'BAB','r':6,'gates':100,'ideal_operator_error_upper':float(err),'ideal_error_exact':str(err),'total_upper':float(total),'total_exact':str(total),'budget':str(eps)},'scope':'exact minimum robust gate count in the three prescribed families; not unrestricted circuits; hypothetical eta and no other errors'}
 Path(__file__).with_name('r03_exact_ring.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data['winner'],indent=2));print('Excluded lower-cost candidates:',len(rows));print('Exact polynomial spectral identities:',data['spectral_identities'])
 # rational angles in QASM, no decimal synthesis approximation.
 q=['OPENQASM 3.0;','include "stdgates.inc";','qubit[4] q;']
 def bx(half=False):
  for i in range(4):q.append(f'rx(7.0/{60 if half else 30}.0) q[{i}];')
 bx(True)
 for r in range(6):
  for i in range(4):
   j=(i+1)%4;q.extend([f'cx q[{i}], q[{j}];',f'rz({"-" if i==3 else ""}3.0/20.0) q[{j}];',f'cx q[{i}], q[{j}];'])
  bx(r==5)
 assert len(q)-3==100
 Path(__file__).with_name('twisted_ring_r03.qasm').write_text('\n'.join(q)+'\n')
if __name__=='__main__':main()
