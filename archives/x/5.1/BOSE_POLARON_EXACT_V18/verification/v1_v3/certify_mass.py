from fractions import Fraction
import sys,json,time
import mpmath as mp
sys.path.insert(0,'/tmp')
from certify_energy import C,D,verify,CACHE
mp.iv.dps=55

def ifrac(a):
 return mp.iv.mpf(a.numerator)/mp.iv.mpf(a.denominator)

def mass_cert(rec,G=8192):
 K=int(rec['K']); c=list(map(int,rec['c_int']));e=int(rec['energy_int']);gam=int(rec['gamma'])
 # recover exact upper residual from verify() with a small extension
 from certify_energy import Fraction
 phimin=c[0]+2*sum(c[1:])
 phimax=abs(c[0])+2*sum(abs(x) for x in c[1:])
 pos=-c[1]-sum(k*k*max(c[k],0) for k in range(2,K+1))
 assert phimin>0 and pos>0
 Rnum=0
 for n in range(-K-13,K+14):
  cj=c[abs(n)] if abs(n)<=K else 0
  a=(n*n*cj)*D-e*cj*(D//C)
  b=a
  for j in range(-K,K+1):
   cl=c[abs(j)];low,high=CACHE.get(abs(n-j),(0,1))
   if cl<0:low,high=high,low
   a+=gam*cl*low;b+=gam*cl*high
  Rnum+=max(abs(a),abs(b))
 tail=Fraction(2*gam*phimax,C)* (Fraction(3,8)**98)/(1-Fraction(3,8)**14)
 residual=Fraction(Rnum,C*D)+tail
 eps=residual/Fraction(phimin,C)
 a=Fraction(1,250)
 diff= a*2*sum(Fraction(n*abs(c[n]),C)/(1-n*a) for n in range(1,K+1))
 assert diff < Fraction(phimin,2*C),'complex strip not certified'
 # analytic trapezoid alias error on average: 2* (4/phi_min^2) e^{-aG}/(1-e^{-aG})
 fmax=4/Fraction(phimin,C)**2
 # exp bound using simple e^{-x}<= (3/8)^floor(x); floors fine
 tmax=Fraction(3,8)**(a*G//1)
 alias=2*fmax*tmax/(1-tmax)
 print('gamma',gam,'strip bound',float(diff),'vs φmin/2',phimin/2/C,'alias',float(alias),flush=True)
 ivc=[mp.iv.mpf(x)/mp.iv.mpf(C) for x in c]
 ss=ivc[0]**2+2*sum((x*x for x in ivc[1:]),mp.iv.mpf(0))
 avg=mp.iv.mpf(0)
 two=mp.iv.mpf(2)
 for j in range(G):
  z=mp.iv.cos(2*mp.iv.pi*j/G)
  t0=mp.iv.mpf(1)
  t1=z
  p=ivc[0]+2*ivc[1]*t1
  for n in range(2,K+1):
   t2=two*z*t1-t0
   p+=2*ivc[n]*t2
   t0,t1=t1,t2
  assert float(p.a)>0
  avg+=1/p**2
 avg/=G
 av=avg+mp.iv.mpf([-1,1])*ifrac(alias)
 Dtrial=1/(ss*av)
 # theta bound via pi^2 <10, L^2=4pi^2<40
 theta=80*eps*Fraction(phimax*phimax,phimin*phimin)
 assert 0<theta<1
 thi=ifrac(theta)
 Dtrue_lo=Dtrial.a * ifrac((1-theta)**2)
 Dtrue_hi=Dtrial.b / ifrac((1-theta)**2)
 Mtrue_lo=2/(1+Dtrue_hi)
 Mtrue_hi=2/(1+Dtrue_lo)
 return dict(gamma=gam,grid=G,D_trial=str(Dtrial),theta=str(float(theta)),D_true_lower=str(Dtrue_lo.a),D_true_upper=str(Dtrue_hi.b),mass_lower=str(Mtrue_lo.a),mass_upper=str(Mtrue_hi.b),avg=str(avg),alias=float(alias))

if __name__=='__main__':
 x=json.load(open(sys.argv[1])); G=int(sys.argv[2]) if len(sys.argv)>2 else 8192
 t=time.time()
 for rec in x['records']:
  print(mass_cert(rec,G),flush=True)
 print('total seconds',time.time()-t)
