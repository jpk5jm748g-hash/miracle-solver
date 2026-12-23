"""Exact local checks of the shareability witness and interval area converse."""
from pathlib import Path
from fractions import Fraction as F
import itertools,json
import mpmath as mp
R=Path(__file__).resolve().parents[1]; checks=0
# Unnormalized v_j = sum_r |r>_R |r>_j |0>_others. d P_i v_j = v_i for i!=j, d v_i otherwise.
for d in range(2,6):
 for l in range(1,7):
  vs=[]
  for j in range(l):
   v={}
   for r in range(d):
    u=[0]*(l+1);u[0]=u[j+1]=r;v[tuple(u)]=1
   vs.append(v)
  for i,j in itertools.product(range(l),repeat=2):
   z={}
   for basis,c in vs[j].items():
    if basis[0]!=basis[i+1]:continue
    for r in range(d):
     u=list(basis);u[0]=u[i+1]=r;u=tuple(u);z[u]=z.get(u,0)+c
   assert z=={u:c*(d if i==j else 1) for u,c in vs[i].items()};checks+=1
# Exact thermal reduction identity and equivalence of the two inequalities.
for d,k,eta,N in itertools.product(range(2,10),range(2,8),[F(n,10) for n in range(1,11)],[F(n,20) for n in range(6)]):
 G=1+N;t=eta/G;D=t+d*(1-t)*N;q=D/G**(d+1);v=t/D;F0=v+(1-v)/d**2
 assert q*((d+1)*v-1)==d*(eta-N)/G**(d+1)
 assert (k*q*F0<=(k*q+(d-1)*min(k*q,1))/d)==(eta-N<=G**(d+1)/k);checks+=1
mp.iv.dps=60;I=mp.iv.mpf
n=1/(mp.iv.exp(I('6.62607015e-34')*I('5e9')/(I('1.380649e-23')*I('.1')))-1);i=I('.1');J=I(20);W=I(5);a=i*(1+n/I('.00005'));X=J**2/W*mp.iv.atan2(W,i); assert X.b < (a/(1+2*a*i/J**2)).a and a.a>(X+2*i).b
upper=4*(a-i)*(X-i*X**2/J**2)/(a+X)**2; assert upper.b<I('.915621').a
print('Exact witness/thermal identities:',checks,'area interval:',upper)
(R/'data/analytic_checks_v9.json').write_text(json.dumps(dict(exact_checks=checks,area_interval=str(upper),area_upper_outward='0.915621'),indent=2)+'\n')
