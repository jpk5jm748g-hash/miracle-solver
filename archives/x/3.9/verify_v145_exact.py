#!/usr/bin/env python3
"""Exact rational, not floating-point, independent N=3 reflected certificate."""
import sympy as s,json
from pathlib import Path
N=3;V=N**3
at=lambda i,j,k:((i%N)*N+(j%N))*N+(k%N)
S=s.zeros(V);D=s.zeros(3*V,V)
r=0
for i in range(N):
 for j in range(N):
  for k in range(N):
   x=at(i,j,k); y=at(i+1,j,k) if i+1<N else at(0,-j,k)
   S[x,y]=1
   for z in [y,at(i,j+1,k),at(i,j,k+1)]:
    D[r,x]=-1;D[r,z]=1;r+=1
C=(s.eye(V)+D.T*D).inv()
R=S-s.eye(V); A=S-S.T; B=s.eye(V)+S.T
vL=list((R*C*R.T).diagonal());vE=list((D*C*D.T).diagonal())
H=B.T*A*C*R.T
ACD=A*C*D.T
term1=2*sum(vL[x]*H[x,x] for x in range(V))
term2=sum(vE[f]*(ACD[:,f].dot(ACD[:,f])) for f in range(3*V))
exact=s.Rational(3,4*V)*(term1-term2)
bound=s.Rational(3,2*13)*(s.Rational(4,8)-min(s.Rational(3,7),s.Rational(2,5)))
assert exact==s.Rational(3114609,43904000)
assert bound==s.Rational(3,260)
assert exact>bound>0
obj=dict(N=3,graph='reflected',T=1,nu=1,Omega=1,
         Mprime_exact=str(exact),Mprime_lower_exact=str(bound),
         longitudinal_min=str(min(vL)),all_physical_max=str(max(vE)),
         proof='exact rational 27x27 K inverse; exact Gaussian Wick identity')
Path(__file__).with_name('V145_EXACT_RATIONAL.json').write_text(json.dumps(obj,indent=2)+'\n')
print('RATIONAL EXACT PASS:',json.dumps(obj))
