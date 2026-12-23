from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent.parent
R,a,b,rb,d=F(1,2),F(3,100),F(3,200),F(3,50),F(2) # um
D=d+R+a+rb;g=d-R-a-rb;L0=F(20)
a0=L0-D
kB=F(1380649,10**29); hmin=F(1054,10**37);hmax=F(1055,10**37);c=F(299792458);temp=F(300)
pi_lo=F(157,50);pi_hi=F(22,7)
k_lo=2*pi_lo*kB*temp/(hmax*c*10**6)
k_hi=2*pi_hi*kB*temp/(hmin*c*10**6)
assert k_lo*g>F(11,10) and k_hi*g<F(6,5)
assert k_lo*a0>14 and k_hi*a0<15

def exp_lower(x,degree): return sum(x**n/F(factorial(n)) for n in range(degree+1))
assert exp_lower(F(11,10),8)>3
assert exp_lower(F(14),40)>10**6
# Optimized Ewald alpha=9/(4L), exact Gaussian tails.
p=F(9,4); delta=F(1,20)
qR=F(1,90); qF=F(1,7)
real_exponent=p*p*(1-delta)**2
reciprocal_exponent=pi_lo**2/p**2
assert exp_lower(real_exponent,22)>90
assert exp_lower(reciprocal_exponent,25)>7

def S(power,q):
    if power==0:return q/(1-q)
    if power==1:return q/(1-q)**2
    if power==2:return q*(1+q)/(1-q)**3
    if power==3:return q*(1+4*q+q*q)/(1-q)**4
    if power==4:return q*(1+11*q+11*q*q+q**3)/(1-q)**5
    raise ValueError(power)
self_bound=2*(F(2,3)*p**3+F(4,5)*delta**2*p**5)
real_pref=3/(1-delta)**3+6*p/(1-delta)**2+4*p**3
real_bound=real_pref*(24*S(2,qR)+2*S(0,qR))
recip_bound=4*pi_hi*(((1+qF)/(1-qF))**3-1)
assert self_bound<16 and real_bound<20 and recip_bound<18
static_constant=F(54)
assert self_bound+real_bound+recip_bound<static_constant

chi_star=F(4,125); kpoly=[F(3),F(18,5),F(36,25)]
q0=F(1,10**6);z_upper=F(15)
mpoly=[F(3)/(1-q0), F(3)*z_upper/(1-q0), z_upper**2/(1-q0)**2]
cK=1/g**3;cM=F(26)/a0**3

def mul(p,q):
 out=[F(0)]*(len(p)+len(q)-1)
 for i,x in enumerate(p):
  for j,y in enumerate(q):out[i+j]+=x*y
 return out

# All n>=1 upper bounds with exponential windows e^{-κ_1 g}<1/3 and e^{-κ_1 (20-D)}<1e-6.
KM=2*cK*cM*sum(t*S(i,q0/F(3)) for i,t in enumerate(mul(kpoly,mpoly)))
MM=cM*cM*sum(t*S(i,q0*q0) for i,t in enumerate(mul(mpoly,mpoly)))
Msum=cM*sum(v*S(i,q0) for i,v in enumerate(mpoly))
assert Msum < 1
u=chi_star**2*pi_hi*R*a*b*rb**3/6
h=chi_star*(pi_hi*R*a*b/2+rb**3/3)
B=F(3)/g**3 + 1
q_bound=F(1,10**8)
assert u*B*B < q_bound
Cstar=2*(1+chi_star)*(1+2*h*B)/(1-q_bound)+2*u*(1+chi_star)*B*B*(1+h*B)/(1-q_bound)**2
assert Cstar<F(207,100) # 2.07

def loss(L):
 m0=static_constant/L**3
 f0=2/g**3
 static=4*d**6*Cstar*F(1,2)*m0*(2*f0+m0)
 positives=4*d**6*Cstar*(KM+MM)
 return static, positives, static+positives

r7=json.loads((ROOT/'results/r7_endpoint_032.json').read_text())
A=F(r7['born_lower'])-F(r7['scatt_upper'])
assert A>F(1,25)
assert A-loss(F(80))[2]>F(1,2000)
assert A-loss(F(100))[2]>F(1,50)
assert A-loss(F(110))[2]>F(1,40)
assert loss(F(100))[2]<F(11,500)

out={
 'title':'R10 certified finite-T3 electromagnetic response relative to R9 isolated-space determinant',
 'scope':'exact passive Maxwell block operator on 3-torus, positive Matsubara modes; static zero-mean electric-potential sector; contrast rectangle 0<chi_A,chi_B<=0.032',
 'geometry_um':{'R':str(R),'a':str(a),'b':str(b),'rB':str(rb),'d':str(d),'D':str(D),'gap':str(g)},
 'bounds':{'kappa_min_um_inv':str(k_lo),'kappa_max_um_inv':str(k_hi),
           'ewald_self':str(self_bound),'ewald_real':str(real_bound),'ewald_recip':str(recip_bound),'ewald_total_ceiling':str(static_constant),
           'KM_positive_modes':str(KM),'MM_positive_modes':str(MM),'Cstar':str(Cstar),'u_max':str(u),'h_max':str(h),'q_bound':str(q_bound),'R7_A':str(A)},
 'results':{},
 'certified': ['R9 archived rational endpoint fractions replayed','Optimized Gaussian Ewald electrostatic Hessian uniform bound <54/L^3 for D/L<=1/20','positive-frequency periodic Yukawa images summed by exact geometric-series polynomials', 'exact Maxwell relative determinant angular derivative bounded via resolvent perturbation in all frequencies','L>=80um full finite-L torque > tau_ref/2000 at theta=0','L>=100um full finite-L torque > tau_ref/50 at theta=0'],
 'limitation':'No fabrication, finite-element simulation, material fit or laboratory detection; theorem uses defined periodic static zero-mode convention'
}
for L in [80,90,100,110,150,200,250,500]:
 st,pos,total=loss(F(L));margin=A-total
 out['results'][str(L)]={'static_loss_exact':str(st),'positive_loss_exact':str(pos),'total_loss_exact':str(total),'positive_margin_exact':str(margin),'static_loss_approx':float(st),'positive_loss_approx':float(pos),'total_loss_approx':float(total),'margin_approx':float(margin)}

import sys
output=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data/_r10stage/r10_certificate.json')
output.parent.mkdir(parents=True,exist_ok=True)
output.write_text(json.dumps(out,indent=2)+'\n')
print('R10 EXACT RATIONAL CERTIFICATE PASS')
print('Gaussian-Ewald scalar image Hessian bound',float(self_bound+real_bound+recip_bound),'<54 / L^3')
print('all-mode norm factor',float(Cstar),'<2.07')
for L in [80,100,150]:
 st,pos,total=loss(F(L))
 print(f'L={L} um: electrostatic correction={float(st):.12g}, nonzero Matsubara correction={float(pos):.12g}, total={float(total):.12g}; guaranteed margin={float(A-total):.12g} tau_ref')
print('Uniform in 0<chi_A,chi_B<=0.032; prescribed R1 Lorentz dispersion and theta=0.')
