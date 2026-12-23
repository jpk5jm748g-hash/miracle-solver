"""Independent rational-arithmetic certificate of the finite control optimum.
No LP solver, floating-point trigonometry, or numerical matrix exponentiation is used.
All analytic coefficient enclosures and feasibility checks use Fraction.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv,json,itertools
R=Path(__file__).resolve().parents[1]; D=R/'data'
q=lambda x:Q(str(x))
S=10**20; E=Q(1,10**14)
def rounded(x): return Q(x.numerator*S//x.denominator,S)
def trig(q2,t):
 # cos(sqrt(q2)*t/2) and sin(sqrt(q2)*t/2)/sqrt(q2), power series in q2.
 z=q2*t*t/4; a=Q(1); b=t/2; ca=a; sb=b
 for k in range(1,100):
  a=-a*z/((2*k-1)*(2*k)); b=-b*z/((2*k)*(2*k+1)); ca+=a; sb+=b
 # Alternating remainders once the tail decreases (verified).
 an=abs(a*z/(199*200)); bn=abs(b*z/(200*201)); assert z < 199*200 and an<Q(1,S) and bn<Q(1,S)
 return rounded(ca),rounded(sb)
def mul(a,b):
 a0,x,y,z=a; b0,u,v,w=b
 return (a0*b0-x*u-y*v-z*w,a0*u+b0*x+y*w-z*v,a0*v+b0*y+z*u-x*w,a0*w+b0*z+x*v-y*u)
def F(o,signs,T):
 ca,sb=trig(o*o+1,T/len(signs)); a=b=(Q(1),Q(0),Q(0),Q(0))
 for s in signs:
  a=mul((ca,sb*o,0,sb*s),a); b=mul((ca,sb*o,0,-sb*s),b)
 # Each single quaternion approximates a unitary to < 8e-20 (q<3).
 # At most 8 segments and both branches: error in F < 1e-14.
 assert len(signs)<=8 and o*o+1<9
 return rounded((1+sum(x*y for x,y in zip(a,b)))/2)
omegas=list(map(q,['0','.65','1.4','2.5'])); true=list(map(q,['.20','.35','.30','.15']))
# ln 1600 = 6 ln 2 + 2 ln 5. ln x = 2 sum r^(2k+1)/(2k+1), r=(x-1)/(x+1).
def ln_bounds(x):
 r=Q(x-1,x+1); a=2*sum(r**(2*k+1)/Q(2*k+1) for k in range(100)); tail=2*r**201/(201*(1-r*r)); return a,a+tail
l2,u2=ln_bounds(2); l5,u5=ln_bounds(5); el=q('.02479542785'); eu=q('.02479542786'); assert el**2 < (6*l2+2*l5)/12000 < (6*u2+2*u5)/12000 < eu**2
obs=list(csv.DictReader((D/'reconstruction.csv').open())); A=[[F(o,[1],Q(3*(j+1),10)) for o in omegas] for j in range(40)]
p=[Q(int(row['plus_count']),int(row['shots'])) for row in obs]; B=A+[[-v for v in a] for a in A]; mid=p+[-v for v in p]; blo=[v+el for v in mid]; bhi=[v+eu for v in mid]
def dot(x,y): return sum(a*b for a,b in zip(x,y))
assert all(dot(a,true)+E<=b for a,b in zip(B,blo))
cert=list(csv.DictReader((D/'control_certificates.csv').open())); assert len(cert)==128 and {row['sequence'] for row in cert}=={'+'+''.join(t) for t in itertools.product('+-',repeat=7)}
out=[]
for row in cert:
 seq=row['sequence']; signs=[1 if s=='+' else -1 for s in seq]; f=[F(o,signs,Q(8)) for o in omegas]
 lam=[min(Q(0),q(row[f'lambda_{j}'])) for j in range(80)]; err=E*sum(abs(v) for v in lam)
 nu=min(f[j]-E-sum(B[k][j]*lam[k] for k in range(80))-err for j in range(4)); lower=dot(bhi,lam)+nu
 x=[max(Q(0),q(row[f'w_{j}'])) for j in range(4)]; x=[v/sum(x) for v in x]; mix=Q(1,10**8); x=[(1-mix)*v+mix*w for v,w in zip(x,true)]
 assert sum(x)==1 and min(x)>=0 and all(dot(a,x)+E<=b for a,b in zip(B,blo))
 upper=dot(f,x)+E; assert lower<=upper
 cost=q('.004')*sum(a!=b for a,b in zip(seq,seq[1:])); out.append((seq,lower,upper,lower-cost,upper-cost))
out.sort(key=lambda r:r[3],reverse=True); best=out[0]; glob=max(r[4] for r in out); runner=max(r[4] for r in out[1:]); assert best[3]>runner
# Report outward-rounded decimal numbers with exact rational endpoints retained in CSV.
def floor12(x): return str(Q(x.numerator*10**12//x.denominator,10**12))
def ceil12(x): return str(-Q((-x).numerator*10**12//(-x).denominator,10**12))
with (D/'exact_control_bounds.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['sequence','F_lower_rational','F_upper_rational','objective_lower_rational','objective_upper_rational']);w.writerows(out)
result={'best':best[0],'F_lower':floor12(best[1]),'F_upper':ceil12(best[2]),'objective_lower':floor12(best[3]),'global_upper':ceil12(glob),'global_gap_upper':ceil12(glob-best[3]),'runner_up_separation_lower':floor12(best[3]-runner),'exactly_verified_schedules':len(out),'coefficient_enclosure':'1e-14','epsilon_lower':str(el),'epsilon_upper':str(eu)}
(D/'exact_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2)); print({k:float(Q(v)) for k,v in result.items() if k in ['F_lower','F_upper','objective_lower','global_upper','global_gap_upper','runner_up_separation_lower']})
