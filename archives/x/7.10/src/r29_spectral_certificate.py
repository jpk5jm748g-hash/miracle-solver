"""Exact smooth-domain polynomial Ritz upper bounds, all-stiffness envelope.
Lower bounds use inherited R25/R16 certified constants, not FEM residuals."""
from r29_polynomial_certificate import *
from scipy.linalg import eigh
from math import isqrt
@lru_cache(None)
def disk(p,q):
 if p%2 or q%2:return F(0)
 s,t=p//2,q//2
 return F(fac(2*s)*fac(2*t),4**(s+t)*fac(s)*fac(t)*fac(s+t+1))*F(1,2)**(2*(s+t)+2)
@lru_cache(None)
def seam_mom(k):
 i,j,h=k
 if h:return F(0)
 return sum((F(math.comb(i,p))*F(2)**(j-p)*disk(p,j) for p in range(i+1)),F(0))
def seam_ip(u,v):
 return sum((a*b*seam_mom(tuple(x+y for x,y in zip(i,j))) for U,V in zip(u,v) for i,a in U[0].items() for j,b in V[0].items()),F(0))
def inertia(A):
 A=[r[:] for r in A];neg=0
 for i in range(len(A)):
  p=A[i][i]
  if not p:raise ArithmeticError('zero pivot')
  neg+=p<0
  for j in range(i+1,len(A)):
   if A[j][i]:
    for k in range(i+1,j+1):
     A[j][k]-=A[j][i]*A[k][i]/p;A[k][j]=A[j][k]
 return neg
# degree 3, all 4 reflection sectors. Exact matrices divided by pi^2.
blocks=[]
for py,pz in itertools.product(range(2),repeat=2):
 ub=[]
 for c in range(3):
  for k in mons(3):
   if k[1]%2!=(py^(c==1)) or k[2]%2!=(pz^(c==2)):continue
   u=[pp(Z)]*3;u[c]=pp(mon(k));ub.append(u)
 eb=list(map(strain,ub));n=len(ub)
 K=[[qpair(eb[i],eb[j])[0] for j in range(n)] for i in range(n)]
 M=[[dot(ub[i],ub[j])[0] for j in range(n)] for i in range(n)]
 S=[[seam_ip(ub[i],ub[j]) for j in range(n)] for i in range(n)]
 blocks.append((K,M,S))
assert sum(len(K) for K,M,S in blocks)==60
assert seam_mom((0,0,0))==F(1,4)
def sqrt_iv(x,den=10**35):
 n=isqrt(x.numerator*den*den//x.denominator);return F(n,den),F(n+1,den)
r1,R1=sqrt_iv(F(4289));r2,R2=sqrt_iv(F(39297))
dlo=[(66-R1)/(67*ph),(201-R2)/(138*ph),2/(69*ph),1/ph,(66+r1)/(67*ph),(201+r2)/(138*ph)]
dhi=[(66-r1)/(67*pl),(201-r2)/(138*pl),2/(69*pl),1/pl,(66+R1)/(67*pl),(201+R2)/(138*pl)]
t=F(1,68086179360);b=F(136172417760)
hard=[F('0.00091147')]*2+[F('0.00107434')]*2+[F('0.00834959')]*2+[F('0.00993610')]*2
# Previous hard bounds quoted with exact outward thresholds.
ref=Path('results/r26_certificate.json')
if ref.exists():hard=[F(x) for x in json.loads(ref.read_text())['all_kappa_ordered_upper_first8']]
rows=[]
for kappa in map(F,['1e-10','1e-8','1e-6','1e-4','0.001','0.01','0.1','1','100']):
 vals=[]
 for K,M,S in blocks:
  N=len(K);Kp=[[K[i][j]+4*kappa*S[i][j]/pl for j in range(N)] for i in range(N)]
  eig=eigh(np.array(Kp,float),np.array(M,float),eigvals_only=True)
  for j in range(min(N,8)):
   den=10**14 if kappa<F('1e-5') else 10**10
   # Offset is only a proposal; exact negative count decides.
   x=F(math.ceil(max(0,eig[j])*den)+10,den)
   for tries in range(8):
    try:count=inertia([[Kp[a][c]-x*M[a][c] for c in range(N)] for a in range(N)])
    except ArithmeticError:count=-1
    if count>=j+1:break
    x+=F(10**(tries+2),den)
   assert count>=j+1
   vals.append(x)
 vals.sort();ups=[min(vals[j],hard[j],kappa*dhi[j] if j<6 else hard[j]) for j in range(8)]
 lows=[]
 for j in range(6):
  A=t*(1+kappa*b)+kappa*dlo[j];D=A*A-4*t*kappa*dlo[j]
  _,dh=sqrt_iv(D);lows.append(2*t*kappa*dlo[j]/(A+dh))
 lows+=[t,t]
 assert all(0<x<=y for x,y in zip(lows,ups))
 rows.append({'kappa':str(kappa),'lower_exact':[str(x) for x in lows],'upper_exact':[str(x) for x in ups],'polynomial_upper_exact':[str(x) for x in vals[:8]],'lower':[float(x) for x in lows],'upper':[float(x) for x in ups]})
 print(str(kappa),'upper 6,7,8',*[float(x) for x in ups[5:]],flush=True)
Path('results/r29_spectral_certificate.json').write_text(json.dumps({'scope':__doc__,'basis_dimension':60,'rows':rows},indent=2)+'\n')
