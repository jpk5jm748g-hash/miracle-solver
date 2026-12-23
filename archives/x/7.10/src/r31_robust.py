"""R31 exact-rational minimax center, passive band, and interior pointwise stress.
The physical peak bound covers the homogeneous embedded torus prism, not adhesive or external junctions."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

def sqrt_iv(x,n=10**30):
    q=isqrt(x.numerator*n*n//x.denominator);return F(q,n),F(q+1,n)
def lo(x):return sqrt_iv(x)[0]
def hi(x):return sqrt_iv(x)[1]
def outer(x,N=10**8):
    l=x.numerator*N//x.denominator;return F(l,N),F(l+1,N)
pl,ph=F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280')
alpha,v,beta,eps=F(3,28),F(1,128),F(1,1000),F(1,10**6)
paths=[Path('results/r30_polynomial_certificate.json'),Path('results/r30_polynomial_high_certificate.json'),Path('results/r31_enriched.json')]
rows=[json.loads(p.read_text())['rows'] for p in paths if p.exists()]
P0=outer(max(F(r[0]['lower_exact']) for r in rows))[0];P1=outer(min(F(r[0]['upper_exact']) for r in rows))[1]
M0=outer(max(F(r[1]['lower_exact']) for r in rows))[0];M1=outer(min(F(r[1]['upper_exact']) for r in rows))[1]
assert 0<M0<M1<P0<P1
A,B=P0-M1,P1-M0;D=A+B
c=(B*(P0+M1)+A*(P1+M0))/D;d=(B*P0*M1+A*P1*M0)/D
e=P1+M0-P0-M1;f=P0*M1-P1*M0
assert e*c+2*f>0
Kopt=(2*e*d+f*c)/(e*c+2*f);assert M1<Kopt<P0
Z2=-Kopt*Kopt+c*Kopt-d
assert Z2>0
h2=(e*Kopt+f)**2/(D*D*Z2);opt=1/(1+h2)
K=outer(Kopt)[0];Z=outer(lo(Z2))[0]
def eta(a,b,z):return z*z*(a+b)**2/((a*a+z*z)*(b*b+z*z))
center=min(eta(P0-K,K-M1,Z),eta(P1-K,K-M0,Z));assert center<=opt
am=P0/(1+beta)-K-alpha*beta;ap=P1/(1-beta)-K+alpha*beta
bm=K-alpha*beta-M1/(1-beta);bp=K+alpha*beta-M0/(1+beta)
assert min(am,bm)>0
Zlo=Z*lo(1-beta);Zhi=Z*hi(1+beta)
lossless=min(eta(am,bm,Zhi),eta(ap,bp,Zlo))
loss_amp=2*alpha*eps/(Z*(1-beta)*(1-eps))
passive=(lo(lossless)-loss_amp)**2;assert lo(lossless)>loss_amp
# Nominal SI power for ideal rods and declared loss budget.
wlo=10**5*lo(2*alpha/ph**2);whi=10**5*hi(2*alpha/pl**2)
Zsi=10**7*Z/whi;aSI=F(1,10**6)
Pout=passive*Zsi*wlo*wlo*(1-beta)*aSI*aSI/2
# Lossless local peak strain certificate. Radii sum <= .29, strictly interior.
# distance to circular core <=sqrt(269)/80; distance to boundary >= .5-sqrt(269)/80>.29.
assert F(21,100)**2>F(269,6400)
dmin=(1-beta)*2*alpha/ph**2;dmax=(1+beta)*2*alpha/pl**2
U2=2*hi(alpha/dmin);F2=2*hi(alpha*dmax)+2*alpha/lo(v);E2=hi(2*alpha);L=alpha/v
G=hi(F(11))/3
best=None
for i in range(20,270):
    r=F(i,1000);R=F(29,100)-r
    K0R=hi(75/(16*pl*R**3));K0r=hi(75/(16*pl*r**3))
    Uinf=K0R*(U2+R*R*F2/2)+hi(R/(4*pl))*F2
    Finf=dmax*Uinf+L*(2+Uinf)
    strain=K0r*(E2+G*r*F2)+G*r*Finf
    if best is None or strain<best[0]:best=(strain,r,R,Uinf,Finf)
strain,r,R,Uinf,Finf=best
# coordinates scaled by L*=.01m, displacement amplitude remains metres.
stress=5*10**11*strain*aSI
assert stress>0
out={'scope':__doc__,'rectangle':[str(x) for x in (P0,P1,M0,M1)],'minimax_K_exact':str(Kopt),'minimax_Z_squared_exact':str(Z2),'minimax_center_exact':str(opt),'minimax_center':float(opt),'K_rounded':str(K),'Z_rounded':str(Z),'rounded_center_exact':str(center),'rounded_center':float(center),'band_lossless_exact':str(lossless),'band_lossless':float(lossless),'band_passive_exact':str(passive),'band_passive':float(passive),'power_W_lower':float(Pout),'power_W_lower_exact':str(Pout),'local_lossless':{'strain_per_incident_displacement_exact':str(strain),'strain_per_incident_displacement':float(strain),'stress_radius':str(r),'displacement_radius':str(R),'displacement_sup_per_incident':float(Uinf),'body_force_sup_per_incident':float(Finf),'nominal_max_Frobenius_stress_Pa_upper':float(stress),'nominal_max_Frobenius_stress_Pa_upper_exact':str(stress),'note':'only homogeneous interior prism and lossless band; not peak on exterior or material interface; no adhesive strength assumed'}}
Path('results/r31_robust.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if 'exact' not in k},indent=2))
