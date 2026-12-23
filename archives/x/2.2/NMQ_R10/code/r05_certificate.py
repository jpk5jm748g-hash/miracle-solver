#!/usr/bin/env python3
"""Exact R05 robust flagged recovery certificate; stdlib only."""
from fractions import Fraction as Q
from itertools import combinations
import json, csv, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def tr(A): return list(map(list,zip(*A)))
def mm(A,B): return [[sum(x*y for x,y in zip(r,c)) for c in tr(B)] for r in A]
def add(A,B): return [[a+b for a,b in zip(r,s)] for r,s in zip(A,B)]
def mul(c,A): return [[c*a for a in r] for r in A]
def outer(v): return [[a*b for b in v] for a in v]
def vec(A): return sum(A,[])
def kron(A,B): return [[a*b for a in row for b in r] for row in A for r in B]
def det(A):
 A=[list(r) for r in A]; z=Q(1); n=len(A)
 for j in range(n):
  k=next((k for k in range(j,n) if A[k][j]),None)
  if k is None:return Q(0)
  if k!=j:A[j],A[k]=A[k],A[j]; z=-z
  a=A[j][j]; z*=a
  for k in range(j+1,n):
   t=A[k][j]/a
   for l in range(j+1,n): A[k][l]-=t*A[j][l]
   A[k][j]=0
 return z
def minors(A):return [det([[A[i][j] for j in k] for i in k]) for n in range(1,len(A)+1) for k in combinations(range(len(A)),n)]
I=[[Q(1),Q(0)],[Q(0),Q(1)]]
O=[[Q(3,5),-Q(4,5)],[Q(4,5),Q(3,5)]]
K0=[[[Q(1),0],[0,Q(4,5)]],[[0,Q(3,5)],[0,0]]]
K1=[mm(O,k) for k in [[[Q(1),0],[0,Q(3,5)]],[[0,Q(4,5)],[0,0]]]]
for K in [K0,K1]:assert add(mm(tr(K[0]),K[0]),mm(tr(K[1]),K[1]))==I
C0,C1=[mul(Q(1,4),add(outer(vec(K[0])),outer(vec(K[1])))) for K in [K0,K1]]
flag0,flag1=Q(81,100),Q(16,25)
# Verify individual optimal duals for unrotated amplitude damping; rotation covariance follows analytically.
for a,K in [(Q(4,5),K0),(Q(3,5),[[[Q(1),0],[0,Q(3,5)]],[[0,Q(4,5)],[0,0]]])]:
 C=mul(Q(1,4),add(outer(vec(K[0])),outer(vec(K[1]))));Y=[[Q(1,4)*(1+a),0],[0,a*(1+a)/4]]
 slack=add(kron(Y,I),mul(-1,C));assert min(minors(slack))==0 and Y[0][0]+Y[1][1]==(1+a)**2/4
 assert slack[0][0]==a/4 and slack[1][1]>0 and slack[2][2]>0
qstar=Q(727,1152)
def vals(t):
 c=(1-t*t)/(1+t*t); s=2*t/(1+t*t);r=Q(3,5)*c+Q(4,5)*s
 return c,s,Q(9,100)+Q(18,25)*c*c,Q(4,25)+Q(12,25)*r*r
assert (flag1-vals(Q(1,2))[2])/(flag0-vals(Q(1,2))[2])==qstar
records=[]
for q in sorted(set([Q(j,100) for j in range(101)]+[qstar])):
 if q>=qstar:
  t=Q(1,2); lo=hi=flag1; lam=Q(0); Y=None; ms=[]
 else:
  a,b=Q(0),Q(1,2)
  for _ in range(48):
   t=(a+b)/2; _,_,f0,f1=vals(t)
   if q*flag0+(1-q)*f0>q*flag1+(1-q)*f1:a=t
   else:b=t
  t=(a+b)/2;c,s,f0,f1=vals(t)
  lo=min(q*flag0+(1-q)*f0,q*flag1+(1-q)*f1)
  cp=-4*t/(1+t*t)**2; sp=2*(1-t*t)/(1+t*t)**2;r=Q(3,5)*c+Q(4,5)*s; rp=Q(3,5)*cp+Q(4,5)*sp
  g0=Q(36,25)*c*cp;g1=Q(24,25)*r*rp;lam=g1/(g1-g0); assert 0<=lam<=1
  V=[[c,-s],[s,c]];v=vec(V);C=add(mul(lam,C0),mul(1-lam,C1));z=mm(C,[[x] for x in v]);B=[[z[0][0],z[1][0]],[z[2][0],z[3][0]]];Y=mm(B,tr(V));assert Y==tr(Y)
  slack=add(kron(Y,I),mul(-1,C));ms=minors(slack);assert min(ms)>=0
  hi=q*(lam*flag0+(1-lam)*flag1)+(1-q)*(Y[0][0]+Y[1][1]);assert 0<=hi-lo<Q(1,10**12)
 records.append(dict(q=str(q),t=str(t),lambda_=str(lam),lower=str(lo),upper=str(hi),gap=str(hi-lo),lower_float=float(lo),upper_float=float(hi),gap_float=float(hi-lo),dual_Y=None if Y is None else [[str(x) for x in row] for row in Y],dual_minors=[str(x) for x in ms]))
summary={'arithmetic':'fractions.Fraction exact','python':sys.version,'cases':len(records),'threshold':str(qstar),'threshold_decimal':float(qstar),'max_gap':max(r['gap_float'] for r in records),'blind':records[0],'records':records}
(ROOT/'data/r05_recovery_certificate.json').write_text(json.dumps(summary,indent=2)+'\n')
with (ROOT/'data/r05_recovery.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['flag_probability','lower','upper','gap']);w.writerows([[float(Q(r['q'])),r['lower_float'],r['upper_float'],r['gap_float']] for r in records])
print(json.dumps({k:v for k,v in summary.items() if k not in ['records','blind']}));print('blind interval',records[0]['lower_float'],records[0]['upper_float']);print('half',next((r['lower_float'],r['upper_float']) for r in records if r['q']=='1/2'))
