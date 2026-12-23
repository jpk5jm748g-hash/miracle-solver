#!/usr/bin/env python3
"""Outward interval evaluation of a rational 32-ECG trial Rayleigh quotient.
mpmath interval arithmetic; Boys entire Taylor series with explicit alternating tail.
The Coulomb lower bound is analytic and coarse, not a high-precision lower bound.
"""
from ecg import *
from mpmath import iv
iv.dps=65
I=iv.mpf
R=I('1.4011');pi=iv.pi;eps=I('1e-53')

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(a,x) for a in A]
def matadd(A,B):return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def inv2(A):
 d=A[0][0]*A[1][1]-A[0][1]*A[1][0];return [[A[1][1]/d,-A[0][1]/d],[-A[1][0]/d,A[0][0]/d]],d

def boy(t):
 # t is a nonnegative interval by construction (square may enclose zero).
 if t.a<0:t=I([0,t.b]);
 if t.a>I(30):
  high=iv.sqrt(pi)/(2*iv.sqrt(t));low=high-iv.exp(-t)/(2*t);return I([low.a,high.b])
 s=I(1);term=I(1);k=0
 while True:
  k+=1;term=term*t/k;v=term/(2*k+1);s=s+(-v if k%2 else v)
  nxt=term*t/(k+1)/(2*k+3)
  if I(k+1)>t.b and nxt.b<eps:
   return s+I([-nxt.b,nxt.b])
  if k>3000:raise RuntimeError('Taylor limit')

def prep(p):
 a,d,c,z1,z2=map(I,p);return [[a+c,-c],[-c,d+c]],[a*z1*R/2,d*z2*R/2]
def prim_i(A,b,C,d):
 Ai,ad=inv2(A);Ci,cd=inv2(C);Bi,bd=inv2(matadd(A,C));v=[x+y for x,y in zip(b,d)];m=mv(Bi,v)
 S=iv.sqrt(iv.sqrt((4*ad*4*cd)**3))/iv.sqrt(bd**3)*iv.exp(dot(v,m)-dot(b,mv(Ai,b))-dot(d,mv(Ci,d)))
 tr=sum(A[i][j]*C[j][k]*Bi[k][i] for i in range(2) for j in range(2) for k in range(2));K=3*tr+2*dot([x-y for x,y in zip(mv(A,m),b)],[x-y for x,y in zip(mv(C,m),d)]);V=I(0)
 for i in range(2):
  beta=1/Bi[i][i]
  for z in [-R/2,R/2]:V-=2*iv.sqrt(beta/pi)*boy(beta*(m[i]-z)**2)
 beta=1/(Bi[0][0]+Bi[1][1]-2*Bi[0][1]);V+=2*iv.sqrt(beta/pi)*boy(beta*(m[0]-m[1])**2)
 return S,S*(K+V+1/R)

def main():
 rawrows=list(csv.reader((D/'ecg_basis.csv').open()))[1:33];p=np.array(rawrows,float);e,c,_=ritz(p,R0);cs=[format(x,'.16g') for x in c[:,0]];P=[prep(p) for p in rawrows];coef=list(map(I,cs));num=I(0);den=I(0)
 for i,(A,b) in enumerate(P):
  for j in range(i+1):
   C,d=P[j];s=I(0);h=I(0)
   for swap in [False,True]:
    cc=[x[::-1] for x in C[::-1]] if swap else C;dd=d[::-1] if swap else d
    for sg in [1,-1]:
     x,y=prim_i(A,b,cc,[sg*z for z in dd]);s+=x/4;h+=y/4
   w=coef[i]*coef[j]*(1 if i==j else 2);num+=w*h;den+=w*s
  if i%8==7:print('interval row',i+1,flush=True)
 assert den.a>0;E=num/den;lower=1/R-4;print("computed interval",E,"den",den,"float",e[0],flush=True);assert E.b<I('-1.17355');assert lower.a>I('-3.287')
 out=dict(n=32,R_bohr='1.4011',trial_coefficients_decimal=cs,rayleigh_interval=str(E),rayleigh_lower=str(E.a),rayleigh_upper=str(E.b),norm_interval=str(den),analytic_ground_lower_interval=str(lower),certified_coarse_ground_enclosure_Eh=['-3.287','-1.17355'],floating_Ritz_Eh=float(e[0]),scope='Nonrelativistic fixed-nuclei H2; ground enclosure coarse; not interval lower near benchmark. Gaussian parameters/coefficients exact decimals; mpmath.iv plus explicit Boys tail.')
 (D/'interval_ritz_results.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
