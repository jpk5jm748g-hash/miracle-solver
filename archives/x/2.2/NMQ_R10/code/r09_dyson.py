"""Directed rational Dyson envelope, all R07 feasible waveforms. No optimizer needed."""
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json,numpy as np,csv
from r08_exchange import cos_bounds, Q as Qold
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data'
Q=100000; P=10**9; N=32
floor=lambda x:x.numerator//x.denominator
ceil=lambda x:-floor(-x)
# cos bounds on grid; all |angle| <= 5/3. Float arrays never used in certification.
# Use coarser grid of 1/10000 to limit exact table computation.
G=10000; M=16668
cl=[];ch=[];sl=[];sh=[]
for i in range(M+1):
 t=F(i,G); c=sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(6)); s=sum((-1)**j*t**(2*j+1)/factorial(2*j+1) for j in range(6))
 cl.append(floor(P*c));ch.append(ceil(P*(c+t**12/factorial(12))));sl.append(floor(P*s));sh.append(ceil(P*(s+t**13/factorial(13))))
cl,ch,sl,sh=map(lambda a:np.array(a,dtype=np.int64),(cl,ch,sl,sh))
def c_lo(a):return cl[(a*G+Q-1)//Q]
def c_hi(a):return ch[(a*G)//Q]
def sin_lo(a):
 # |a| <= Amax/2 < 1.658. For negative, use upper at a grid endpoint unless extremum crossed.
 return np.where(a>=0, np.minimum(sl[(np.abs(a)*G)//Q],sl[(np.abs(a)*G+Q-1)//Q]),-np.where(np.abs(a)*100000>=157079*Q, P,np.maximum(sh[(np.abs(a)*G)//Q],sh[(np.abs(a)*G+Q-1)//Q])))
# sine lower for interval crossing negative minimum uses -1 below conservative pi/2 cutoff
ij=np.array([(i,j) for i in range(N) for j in range(i+1)],dtype=int); i,j=ij.T; w2=np.where(i==j,1,2)
ijk=np.array([(i,j,k) for i in range(N) for j in range(i+1) for k in range(j+1)],dtype=int); I,J,K=ijk.T; w3=np.where(I==K,1,np.where((I==J)|(J==K),3,6))
assert w2.sum()==N**2 and w3.sum()==N**3

def pref(t):
 if t<=1:return t*t
 if t<=2:return 2*t-1
 return 4-(3-t)**2

def phase_at(t,a,b):
 # theta-A*t/3 bounded by sqrt(t*(3-t)/3 * (E-A²/3)).
 rad=F(43,10)-a*a/3; assert rad>=0
 r=F(isqrt(floor(Q*Q*t*(3-t)/3*rad))+1,Q)
 lo=max(F(0),a-pref(3-t),a*t/3-r)
 hi=min(b,pref(t),b*t/3+r)
 return floor(Q*lo),ceil(Q*hi)
rows=list(csv.DictReader((DATA/'r08_area_bound.csv').open())); out=[]
for row in rows:
 a,b=F(row['area_lo']),F(row['area_hi']); al=floor(Q*a/2); bh=ceil(Q*b/2)
 nodes=[phase_at(F(3*k,N),a,b) for k in range(N+1)]; L=np.array([x[0] for x in nodes[:-1]]); H=np.array([x[1] for x in nodes[1:]])
 dl=np.maximum(0,L[i]-H[j]); dh=np.minimum(ceil(Q*b),H[i]-L[j]); arlo=np.maximum(-bh,al-dh); arhi=np.minimum(bh,bh-dl)
 absmax=np.maximum(np.abs(arlo),np.abs(arhi)); J2lo=F(int(np.sum(w2*c_lo(absmax)))*9,2*N*N*P)
 # min sin on interval: endpoints or -1 if it contains -pi/2 (conservative cutoff)
 sinmin=np.minimum(sin_lo(arlo),sin_lo(arhi));sinmin=np.where((arlo*100000<=-157079*Q)&(arhi*100000>=-157080*Q),-P,sinmin)
 Jslo=F(int(np.sum(w2*sinmin))*9,2*N*N*P)
 dl=np.maximum(L[K],L[I]-H[J]+L[K]);dh=np.minimum(H[I],H[I]-L[J]+H[K]); arlo=np.maximum(-bh,al-dh); arhi=np.minimum(bh,bh-dl)
 minabs=np.maximum(0,np.maximum(arlo,-arhi)); J3hi=F(int(np.sum(w3*c_hi(minabs)))*27,6*N**3*P)
 d=F(3,10); q=F(9,10)
 even_tail=sum(q**r/factorial(r) for r in (4,6,8,10))+q**12/factorial(12)/(1-q*q/F(182))
 odd_tail=q**7/factorial(7)/(1-q*q/F(72))
 # Fifth order positive coefficient cos >= cos(b/2), remainder sign agnostic.
 zlo=max(F(0),d*F(row['I_lower'])-d**3*J3hi+q**5/factorial(5)*F(int(c_lo(bh)),P)-odd_tail)
 wupper=F(int(c_hi(al)),P)-d*d*J2lo+even_tail
 wlo=max(F(0),-wupper)
 # upper sine(A/2): safe grid upper and saturation near pi/2
 sinupper=F(1) if bh*100000>=157079*Q else F(int(max(sh[(bh*G)//Q],sh[(bh*G+Q-1)//Q])),P)
 xupper=sinupper-d*d*Jslo+even_tail
 R=zlo*zlo+wlo*wlo; assert R<=1
 sq=F(isqrt(floor(P*P*(1-R)))+1,P)
 hi=(2+2*min(sq,xupper)-R)/4
 # zero-detuning upper: (1+sin(A/2))²/4
 hi=min(hi,(1+sinupper)**2/4,F(row['fidelity_upper']))
 out.append(dict(a=str(a),b=str(b),J2lo=str(J2lo),J3hi=str(J3hi),Jslo=str(Jslo),zlo=str(zlo),wabslo=str(wlo),xupper=str(xupper),upper=str(hi)))
worst=max(out,key=lambda r:F(r['upper'])); old=json.loads((DATA/'r08_exchange_certificate.json').read_text());upper=F(worst['upper']);lower=F(old['best']['lower_exact'])
assert lower<=upper<=F(old['upper_exact'])
with (DATA/'r09_dyson_cells.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
cert={'upper_exact':str(upper),'upper':float(upper),'lower_exact':str(lower),'lower':float(lower),'gap':float(upper-lower),'prior_upper':old['upper'],'worst_cell':worst,'area_cells':len(out),'time_cells':N,'ordered_triple_cells_per_area':len(I),'ordered_pair_cells_per_area':len(i),'scope':'all R07/R08 controls; signed Dyson terms, phase envelope, exact integer quadrature; upper not exact maximizer'}
(DATA/'r09_dyson_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print(json.dumps(cert,indent=2))
