"""Reproduce free-field, local-observable and local-learning examples.
Exact parameter certificates use Fraction; dense comparisons use ordinary floats.
"""
from fractions import Fraction as F
from math import factorial,isqrt,ceil,exp,pi
from pathlib import Path
import numpy as np,json
from scipy.linalg import expm
from simulate import pauli,X,Y,Z,I,ring,norm
P=Path(__file__).parent

def rootup(x,s=10**12):
 n=isqrt(x.numerator*s*s//x.denominator);return F(n+(n*n*x.denominator<x.numerator*s*s),s)
def free_field():
 # E=1/10000, Lambda=4, T=1, L=2pi, mass=1. a <= 1/40.
 # pi<22/7 gives 2pi/255 <1/40; cutoff fits Nyquist.
 E=F(1,10000);Lam=F(4);N=255;T=F(1);a=F(1,40)
 tail=rootup(E/Lam)+E/Lam;disp=T*a*a*Lam**3/12
 assert tail+disp<F(1,100)
 # Exact mode count and energy bound via omega >=1; crude upper dimension.
 modes=sum(i*i+j*j+k*k<=15 for i in range(-4,5) for j in range(-4,5) for k in range(-4,5))
 from math import comb,prod
 from collections import Counter
 from itertools import combinations_with_replacement
 shells=Counter(1+i*i+j*j+k*k for i in range(-4,5) for j in range(-4,5) for k in range(-4,5) if i*i+j*j+k*k<=15)
 dim=comb(modes+4,4); counts=[1];S=10**12
 for p in range(1,5):
  count=0
  for tup in combinations_with_replacement(sorted(shells),p):
   low=sum(isqrt(x*S*S) for x in tup);high=sum(isqrt(x*S*S)+(isqrt(x*S*S)**2<x*S*S) for x in tup)
   if high<=4*S:count+=prod(comb(shells[q]+c-1,c) for q,c in Counter(tup).items())
   else:assert low>4*S, ('unresolved threshold',tup)
  counts.append(count)
 exact=sum(counts)
 return {'E':str(E),'Lambda':str(Lam),'T':str(T),'N':N,'a_upper':str(a),'tail_upper':str(tail),'dispersion_upper':str(disp),'total_exact':str(tail+disp),'modes':modes,'dimension_upper':dim,'qubits_upper':(dim-1).bit_length(),'exact_shell_counts':counts,'dimension_exact':exact,'qubits_exact':(exact-1).bit_length()}

def local_lightcone():
 # six-site chain, H=J sum ZZ + g sum X. terms per site <=3.
 n=6;J=F(1,5);t=F(1,4);k=2;Delta=3;s=1
 mats=[float(J)*pauli(n,i,X) for i in range(n)]+[float(J)*pauli(n,i,Z)@pauli(n,i+1,Z) for i in range(n-1)]
 supports=[{i} for i in range(n)]+[{i,i+1} for i in range(n-1)]
 H=sum(mats);U=expm(-1j*float(t)*H);O=pauli(n,0,Z);T=U.conj().T@O@U
 a=2*J*k*Delta*t
 # e^a <= 1/(1-a), a<1, exact rational upper bound.
 rows=[]
 for R in range(1,5):
  HR=sum(M for M,S in zip(mats,supports) if S<=set(range(R+1))); V=expm(-1j*float(t)*HR)
  b=F(s,k)*a**(R+1)/factorial(R+1)/(1-a);actual=norm(T-V.conj().T@O@V)
  assert actual<=float(b)+1e-12
  rows.append({'radius':R,'operator_error_float':actual,'analytic_upper':str(b),'bound_float':float(b)})
 return rows

def learning():
 n=4;A,B=ring(n,-1);H=A+B;d=2**n;J=F(7,10);Delta=3;k=2
 # H terms are 4 ZZ with one twist, and 4 X. For each P choose Q at a site.
 terms=[]
 for i in range(n):terms.append((pauli(n,i,X),pauli(n,i,Z),F(7,10)))
 for i in range(n):terms.append((pauli(n,i,Z)@pauli(n,(i+1)%n,Z),pauli(n,i,X),F(-9 if i==n-1 else 9,20)))
 M2=(2*J*Delta)**2*k
 rows=[]
 for t in (F(1,20),F(1,100),F(1,1000)):
  U=expm(-1j*float(t)*H);b=t*M2/4;errs=[]
  for P0,Q,c in terms:
   R=1j*P0@Q;est=np.trace(R@U.conj().T@Q@U).real/(2*d*float(t));errs.append(abs(est-float(c)))
  assert max(errs)<=float(b)+1e-12
  rows.append({'t':str(t),'max_error_float':max(errs),'bias_bound_exact':str(b)})
 return rows
if __name__=='__main__':
 data={'free_field':free_field(),'local_lightcone':local_lightcone(),'learning':learning(),'provenance':'Fraction bounds; numerical local matrix checks are ordinary floating point; no external or device execution'}
 (P/'r03_bounds.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
