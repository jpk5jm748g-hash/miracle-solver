"""Exact-rational continuous box certification from outward discrete Schur enclosures.
Scope: R35 P1 model on binary64 vertices, ideal rigid supports/caps, axial rods/leads and passive load.
No smooth continuum/CAD or real-material certification. All input bounds taken as exact binary64 endpoints.
"""
from fractions import Fraction as F
import math,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
P=(F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280'))
def iv(x):x=F(x);return x,x
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 s=[x*y for x in a for y in b];return min(s),max(s)
def div(a,b):assert b[0]>0 or b[1]<0;return mul(a,(1/b[1],1/b[0]))
def ab(a):return max(abs(a[0]),abs(a[1]))
def sqrtlo(a):
 assert a>=0;n=10**25;return F(math.isqrt(a.numerator*n*n//a.denominator),n)
def sqrtiv(a):return sqrtlo(a[0]),sqrtlo(a[1])+F(1,10**25)
def zadd(a,b):return add(a[0],b[0]),add(a[1],b[1])
def zsub(a,b):return sub(a[0],b[0]),sub(a[1],b[1])
def zmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def zscale(a,b):return mul(a[0],b),mul(a[1],b)
def zdivide(a,b):return div(a[0],b),div(a[1],b)
def zi(a):return neg(a[1]),a[0]
def zabs2(a):return ab(a[0])**2+ab(a[1])**2
def rationalize(a):return tuple(F.from_float(float(v)) for v in a)
def normrows(M):return max(max(sum(ab(v) for v in r) for r in M),max(sum(ab(M[i][j]) for i in range(2)) for j in range(2)))
def cos_sinc(t2,offset):
 # cos and sinc alternating expansions, valid 0<=t²<=1. Terms through j=6 plus remainder.
 assert 0<=t2[0]<=t2[1]<=1
 s=iv(0);p=iv(1)
 for j in range(7):
  term=div(p,iv(math.factorial(2*j+offset)));s=add(s,term if j%2==0 else neg(term));p=mul(p,t2)
 return s[0]-p[1]/math.factorial(14+offset),s[1]
def outward_floor(x,places=12):n=10**places;return F(x.numerator*n//x.denominator,n)
def outward_ceil(x,places=12):return -outward_floor(-x,places)
def pair(x,places=12):return [str(outward_floor(x[0],places)),str(outward_ceil(x[1],places))]
def fmt(x,upper=False,places=12):return float((outward_ceil if upper else outward_floor)(x,places))
# independent Machin validation
s=lambda t,n:sum(((-1)**k*t**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
def atan(t,n):a=s(t,n);b=a+(-1)**n*t**(2*n+1)/F(2*n+1);return min(a,b),max(a,b)
a,b=atan(F(1,5),32);c,d=atan(F(1,239),12);assert P[0]<16*a-4*d<16*b-4*c<P[1]
r=json.loads((root/'results/r37_verified_discrete.json').read_text());assert r['completed'] and len(r['rows'])==21
base=json.loads((root/'results/r35_fem.json').read_text())['rows'][-1]['design']
L=F('0.01'); mu=F(10**9); rho=F(1000); E=F(2500000000); A=F(2,10**6); cs=F(1000); f0=F('2345.1297'); omega0=mul(iv(2*f0),P); z0=mul(mul(omega0,omega0),iv((L/cs)**2));Zunit=mu*L; amp=F(1,10**6); ell0=F(1,10000); dL=F(1,10**6);dr=F(1,10**6);dm=F(1,10000)
lengths=[(F(str(l))-dL,F(str(l))+dL) for l in base['spring_length_m']];radius=(F(str(base['lead_radius_m']))-dr,F(str(base['lead_radius_m']))+dr);mass=(F(str(base['mass_normalized']))*(1-dm),F(str(base['mass_normalized']))*(1+dm));Ichar=sqrtiv(iv(E*rho));C=mul(mul(P,mul(radius,radius)),Ichar)
sqrt2=sqrtlo(F(2)); load_real=(F(99,100),F(100,99)); load_im=(F(-199,19800),F(199,19800)) # (100/99 - .99)/2 =199/19800
# Exact rounded mesh min tetra-volume, used for a conservative discrete pointwise stress bound.
vol=F.from_float(r['assembly']['min_volume_lower'])*L**3

def cell(row,i,lossrel):
 x=F(i-10,10000); half=F(1,20000); xx=(max(F(-1,1000),x-half),min(F(1,1000),x+half));ww=add(iv(1),xx);ws=1+x;rat=div(ww,iv(ws));omega=mul(omega0,sqrtiv(ww));z=mul(z0,ww);ls=mul(iv(ell0),sqrtiv(iv(ws)));l1=mul(mul(iv(ell0),lossrel),sqrtiv(ww));cc=ab(sub(iv(1),rat))+ab(sub(l1,mul(rat,ls)))
 DRe=[[rationalize(row['D_real_interval'][j][k]) for k in range(2)] for j in range(2)];DIm=[[rationalize(row['D_imag_interval'][j][k]) for k in range(2)] for j in range(2)];ds=normrows(DIm)
 # K-orthogonal lifting: on internal modes the norm multiplier is bounded by the
 # largest eigenvalue of [[1,-a],[-a,a²+b²]], a=(1-r)/ell_1, b=r ell_s/ell_1.
 aa=ab(sub(iv(1),rat))/l1[0]; bb=rat[1]*ls[1]/l1[0]; bb2=aa**2+bb**2
 Lmax=max(F(1),(1+bb2+sqrtiv(iv((1-bb2)**2+4*aa**2))[1])/2)
 Vnorm=sqrtiv(iv(Lmax))[1];err=cc/ls[0]*Vnorm*ds
 D=[[add(mul(rat,DRe[j][k]),(-err,err)) for k in range(2)] for j in range(2)];d_im=l1[1]/ls[0]*Lmax*ds
 # Uniform interval of exact spring K = E A/l * cos(t)/sinc(t); t² = ω²ρl²/E.
 ks=[]; rod_t=[]
 for l in lengths:
  t2=mul(mul(mul(omega,omega),iv(rho/E)),mul(l,l));co=cos_sinc(t2,0);si=cos_sinc(t2,1);rod_t.append(si);ks.append(div(mul(iv(E*A/Zunit),co),mul(l,si)))
 zin=div(mul(omega,C),iv(Zunit)); zout=mul(zin,load_real);react=mul(zin,load_im)
 Dorig=[[D[j][k] for k in range(2)] for j in range(2)]
 D[0][0]=add(D[0][0],sub(ks[0],mul(z,mass)));D[1][1]=sub(add(D[1][1],sub(ks[1],mul(z,mass))),react)
 zz=sqrtiv(mul(zin,zout));Real=[[div(D[0][0],zin),add(div(D[0][1],zz),iv(1))],[add(div(D[1][0],zz),iv(1)),div(D[1][1],zout)]]
 e_re=normrows(Real); d=d_im/min(zin[0],zout[0]);e=e_re+d
 assert e<sqrt2
 q=sqrt2-e; ref=2*e*e/q**2; absorb=4*d/q**2
 # Sharper exact reflection numerator; keep common z*m and common stiffness out of differences.
 Qim=[[add(mul(rat,DIm[j][k]),(-err,err)) for k in range(2)] for j in range(2)]
 for j in range(2):
  for k in range(2):
   ql,qh=Qim[j][k];Qim[j][k]=(max(ql,F(0) if j==k else -d_im),min(qh,d_im));assert Qim[j][k][0]<=Qim[j][k][1]
 B11=zdivide((D[0][0],Qim[0][0]),zin); B22=zdivide((D[1][1],Qim[1][1]),zout); B12=zdivide((D[0][1],Qim[0][1]),zz);B21=zdivide((D[1][0],Qim[1][0]),zz)
 # Q11-Q22: cancel common frequency and nominal mass; remaining mass difference is independent.
 qdiffR=add(add(sub(Dorig[0][0],Dorig[1][1]),sub(ks[0],ks[1])),add(neg(mul(z,sub(mass,mass))),react));qdiffI=sub(Qim[0][0],Qim[1][1]);bdiff=zadd(zdivide((qdiffR,qdiffI),zin),zscale((D[1][1],Qim[1][1]),sub(div(iv(1),zin),div(iv(1),zout))))
 one=(iv(1),iv(0));ii=(iv(0),iv(1));N=zadd(zadd(zmul(zsub(one,B12),zadd(one,B12)),zmul(B11,B22)),zi(bdiff))
 det=zsub(zmul(zadd(B11,ii),zadd(B22,ii)),zmul(B12,B21));detlower=max(q*q,-det[0][1],det[0][0],-det[1][1],det[1][0]);assert detlower>0
 ref=min(ref,zabs2(N)/detlower**2);pnorm2=min(4/q**2,4*(zabs2(zadd(B22,ii))+zabs2(B21))/detlower**2);absorb=min(absorb,d*pnorm2)
 eta=1-ref-absorb;assert eta>0
 pin=mul(iv(amp**2/2),mul(C,mul(omega,omega)));power=pin[0]*eta
 pnorm=sqrtiv(iv(pnorm2))[1]; pmax=amp*pnorm*sqrtiv((F(1),max(F(1),zin[1]/zout[0])))[1]
 rodstress=max(E*pmax/(l[0]*si[0]) for l,si in zip(lengths,rod_t))
 # Exact material-energy balance: q_elastic <= 2 P_in A_abs/(omega ell).
 energy=2*pin[1]*absorb/(omega[0]*l1[0]);
 # Frobenius stress: C^2 <= ||C|| C, so constant strain on each tetrahedron.
 body_stress=sqrtiv((F(0),5*mu*(1+l1[1]**2)*energy/vol))[1]
 sleeve_stress=sqrtiv((F(0),F(2000000)*(1+l1[1]**2)*energy/vol))[1]
 # ideal individual circular rod, pinned ends; assumes axial loading only
 I=(A/2)**2/(4*P[1]);euler=P[0]**2*E*I/max(l[1] for l in lengths)**2;ratio=euler/(rodstress*A/2)
 return {'i':i,'x_interval':pair(xx),'eta_lower':fmt(eta),'power_lower_W':fmt(power,places=15),'e_upper':fmt(e,True),'d_upper':fmt(d,True),'reflection_upper':fmt(ref,True),'absorption_upper':fmt(absorb,True),'body_Schur_real_variation_upper':fmt(err,True),'rod_stress_upper_Pa':fmt(rodstress,True,3),'rod_Euler_ratio_lower':fmt(ratio,places=6),'pad_displacement_upper_m':fmt(pmax,True,15),'total_elastic_energy_upper_J':fmt(energy,True,15),'body_element_stress_upper_Pa':fmt(body_stress,True,3),'sleeve_element_stress_upper_Pa':fmt(sleeve_stress,True,3)}
reports=[]
for name,loss in [('nominal_loss',(F(1),F(1))),('independent_10pct_center_loss',(F(9,10),F(11,10)))]:
 rows=[cell(row,i,loss) for i,row in enumerate(r['rows'])];summary={k:(min if ('lower' in k) else max)(v[k] for v in rows) for k in rows[0] if k not in ['i','x_interval']}
 reports.append({'case':name,'loss_relative_interval':pair(loss),'cells':rows,'summary':summary});print(name,summary,flush=True)
# Save exact specifications and conservative decimal bounds.
out={'scope':__doc__,'proof':'D1-rD0=c V0^T K V1, K energy bound from positive damping; Schur scattering norm perturbation; exact rational outward trigonometric and impedance intervals.','frequency_squared_relative_interval':['-1/1000','1/1000'],'independent_tolerances':{'rod_length_m':'±1/1000000','lead_radius_m':'±1/1000000','terminal_mass_relative':'±1/10000','output_load_relative':'±1/100'},'reports':reports}
(root/'results/r37_uniform_budget.json').write_text(json.dumps(out,indent=2)+'\n')
