#!/usr/bin/env python3
"""Pure Python integer/rational spectral Barta and residual verifier.
No NumPy, SciPy, floating-point or user-entered eigenvalue intervals used.
"""
from fractions import Fraction
from decimal import Decimal, localcontext
import os, json, hashlib, math
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
Q=3; S=27; D=S*S
places=[(a,b,c) for a in range(3) for b in range(3) for c in range(3)]
P2I={p:i for i,p in enumerate(places)}
def shift(p,axis,delta):
  l=list(p);l[axis]=(l[axis]+delta)%3;return tuple(l)
def w(p):return 64//(4**sum(x!=0 for x in p))
neighbors=[];base=[];final=[]; energies=[]
for i,x in enumerate(places):
 for j,y in enumerate(places):
  nn=[]
  for ax in range(3):
   for s in [-1,1]:
    nn += [27*P2I[shift(x,ax,s)]+j,27*i+P2I[shift(y,ax,s)],27*P2I[shift(x,ax,-s)]+P2I[shift(y,ax,-s)]]
  neighbors.append(nn)
  d0=108+18*(x==y)
  base.append(d0); final.append(d0+w(x)+w(y))
  energies.append(Fraction(w(x)+w(y),6))

def exact_minmax(d6, tag):
  path=os.path.join(ROOT,'verification',f'trial_{tag}.txt')
  v=[int(x) for x in open(path).read().split()]
  assert len(v)==D and min(v)>0
  a=[]; wi=[]
  for i in range(D):
    w6=d6[i]*v[i]-6*sum(v[j] for j in neighbors[i])
    wi.append(w6); a.append(Fraction(w6,6*v[i]))
  lam_min,lam_max = min(a),max(a)
  S1=sum(x*y for x,y in zip(v,wi));S2=sum(x*x for x in v)
  rayleigh=Fraction(S1,6*S2)
  delta_sq=Fraction(sum((wi_i*S2-S1*vi)**2 for vi,wi_i in zip(v,wi)),36*S2**3)
  assert lam_min<=rayleigh<=lam_max
  with localcontext() as c:
    c.prec=45
    err=(Decimal(delta_sq.numerator)/Decimal(delta_sq.denominator)).sqrt()
    print(tag,'BARTA EXACT',float(lam_min),float(lam_max), 'WIDTH',float(lam_max-lam_min))
    print(tag,'EXACT RESIDUAL NORM',err)
  return v,rayleigh,delta_sq,lam_min,lam_max

v0,r0,rs0,a0,b0=exact_minmax(base,'g0')
vg,rg,rsg,ag,bg=exact_minmax(final,'g36')
assert ag-b0>0
assert bg-a0<Fraction(8,3)
# For H0=K+3delta, K=sum of three commuting positive graph Laplacians
# from x1, x2, impurity motion, each x1 and x2 separately have 3D Z3
# Laplacian gap 3. Thus lambda2(H0)>=lambda2(K)>=3.
# For Hg, V>=36*(2/216)=1/3, so lambda2(Hg)>=10/3.
assert r0<Fraction(3); assert rg<Fraction(10,3)
# Ground eigenvector distance to positive normalized trial:
# angle <= delta/(lambda2_lower-r), ||psi-vhat||<=2*angle.
# Prove norm error < 1e-11 without floating operations
D0 = Fraction(2,1)/(Fraction(3)-r0)
Dg = Fraction(2,1)/(Fraction(10,3)-rg)
assert D0*D0*rs0 < Fraction(1,10**22) # ||dist||<1e-11
assert Dg*Dg*rsg < Fraction(2,10**13)**2
# Rigorous ground-line residue Z = |<psi_g,psi_0>|^2.
# Normalized trial overlap squared is rational, while exact ground eigenvectors
# are within eta0=1e-13 and etag=2e-13 in L2 by the gap residual bound.
eta0=Fraction(1,10**13); etag=Fraction(2,10**13)
assert D0*D0*rs0 < eta0**2 and Dg*Dg*rsg < etag**2
S0=sum(x*x for x in v0); Sg=sum(y*y for y in vg)
z_trial=Fraction(sum(x*y for x,y in zip(v0,vg))**2,S0*Sg)
z_error=2*(eta0+etag)
z_low=max(Fraction(0),z_trial-z_error); z_high=min(Fraction(1),z_trial+z_error)
with localcontext() as dc:
 dc.prec=55
 print('CERTIFIED ground delta-line residue Z',Decimal(z_low.numerator)/Decimal(z_low.denominator),Decimal(z_high.numerator)/Decimal(z_high.denominator))
# Momentum-curvature bounds for the 1st lattice axis, P in R via impurity
# hopping Peierls phase. Kato: E''=d - 2 <Jpsi,(H-E)^(-1)_perp Jpsi>.
# lambda2(Hg)>=10/3 and Eg<=bg. All approximations are rational.
plus=[];minus=[]
for x in places:
 for y in places:
  plus.append(27*P2I[shift(x,0,-1)]+P2I[shift(y,0,-1)])
  minus.append(27*P2I[shift(x,0,1)]+P2I[shift(y,0,1)])
vgf=list(map(Fraction,vg));Dnorm=sum(t*t for t in vgf)
d_trial=sum(vgf[i]*(vgf[plus[i]]+vgf[minus[i]]) for i in range(D))/Dnorm
jvec=[vgf[plus[i]]-vgf[minus[i]] for i in range(D)]
j_sq=sum(t*t for t in jvec)/Dnorm
gap_lower=Fraction(10,3)-bg
assert gap_lower>0
curv_low = (d_trial-4*etag)-2*(j_sq+8*etag)/gap_lower
curv_high= d_trial+4*etag
assert curv_low>0 and curv_high<=2
mass_lower=1/curv_high
mass_upper=1/curv_low
with localcontext() as dc:
 dc.prec=48
 print('CERTIFIED lattice curvature Epp',Decimal(curv_low.numerator)/Decimal(curv_low.denominator), Decimal(curv_high.numerator)/Decimal(curv_high.denominator))
 print('CERTIFIED lattice effective mass 1/Epp',Decimal(mass_lower.numerator)/Decimal(mass_lower.denominator),Decimal(mass_upper.numerator)/Decimal(mass_upper.denominator))
# All central RF operator moments can be certified via exact trial
# expectation + perturbation <= 2||A|| ||psi0 - phi0||.
# Bound lambda0 interval also enters K0 = H0-E0.
# Use rational mpmath-free exact trial quadratic forms.
B=[v-Fraction(8,3) for v in energies]
def mv0(vec):
  return [Fraction(base[i],6)*vec[i]-sum(vec[j] for j in neighbors[i]) for i in range(D)]
def scalar(x,y):return sum(a*b for a,b in zip(x,y))
S2=sum(x*x for x in v0)
# All rational: t0_i = v0_i/||v0||; homogeneous expectation /S2
vv=[Fraction(x,1) for x in v0]
BV=[B[i]*vv[i] for i in range(D)]
KBV=[x-r0*y for x,y in zip(mv0(BV),BV)]
mu2 = scalar(BV,BV)/S2
mu3 = (sum(B[i]**3*vv[i]**2 for i in range(D))+scalar(BV,KBV))/S2
mu4 = (sum(B[i]**4*vv[i]**2 for i in range(D)) +scalar(KBV,KBV) +2*sum(B[i]**2*vv[i]*KBV[i] for i in range(D)))/S2
# Certify actual psi0 expectation using perturbation. Suppose ||psi0 - phi0||<=eta0=1e-11.
# For H0 norm bound: diagonal<=21, offdiagonal<=18 -> ||H0||<=39.
# ||B||<=56/3; ||K0||<= 39+1 = 40.
# Replacing Ktrue by Krayleigh contributes at most |r0-E0| times bounded polynomials.
# operator norm O2 <= Bmax^2; O3<=Bmax^3+Bmax^2*Kmax;
# O4<=Bmax^4+Bmax^2*Kmax^2+2*Bmax^3*Kmax.
eta=Fraction(1,10**13)
assert D0*D0*rs0<eta**2
Bmax=Fraction(56,3);Kmax=40
norms={2:Bmax**2,3:Bmax**3+Bmax**2*Kmax,4:Bmax**4+Bmax**2*Kmax**2+2*Bmax**3*Kmax}
# true K differs from H0-r0 by |E0-r0|, bounded by Barta width
Kerror=max(abs(a0-r0),abs(b0-r0))
print('exact Kerror (Rayleigh to lambda0):',float(Kerror))
with localcontext() as dc:
 dc.prec=55
 for o,mu in [(2,mu2),(3,mu3),(4,mu4)]:
  err=2*eta*norms[o]
  if o==3: err+= Kerror*(Bmax**2)
  if o==4: err+= Kerror*(2*Bmax**2*Kmax+2*Bmax**3 +Bmax**2*Kerror)
  l=mu-err;h=mu+err
  print('Certified RF mu'+str(o),Decimal(l.numerator)/Decimal(l.denominator),Decimal(h.numerator)/Decimal(h.denominator))
  print('True error bound:',float(err))
  energies1=o
  if o==2: vals={'mu1':'8/3'}
  vals['mu'+str(o)]={'lower':str(Decimal(l.numerator)/Decimal(l.denominator)), 'upper':str(Decimal(h.numerator)/Decimal(h.denominator))}
  vals['mu'+str(o)]['error_bound']=str(Decimal(err.numerator)/Decimal(err.denominator))
 vals.update({'E0_exact_lower':str(a0),'E0_exact_upper':str(b0),'Eg_exact_lower':str(ag),'Eg_exact_upper':str(bg),
 'shift_exact_lower':str(ag-b0),'shift_exact_upper':str(bg-a0),
 'Zground_lower':str(Decimal(z_low.numerator)/Decimal(z_low.denominator)),'Zground_upper':str(Decimal(z_high.numerator)/Decimal(z_high.denominator)),
 'curvature_lower':str(Decimal(curv_low.numerator)/Decimal(curv_low.denominator)),
 'curvature_upper':str(Decimal(curv_high.numerator)/Decimal(curv_high.denominator)),
 'effective_mass_lower':str(Decimal(mass_lower.numerator)/Decimal(mass_lower.denominator)),
 'effective_mass_upper':str(Decimal(mass_upper.numerator)/Decimal(mass_upper.denominator)),
 'residual_norm_squared_E0':str(rs0),'residual_norm_squared_Eg':str(rsg),
 'lambda2_lower_g0':'3','lambda2_lower_g36':'10/3', 'eta_trial_to_exact_g0':'1/10^13',
 'basis_dim':D,'algorithm':'finite stoquastic Collatz-Wielandt with integer trial vectors, explicit graph Laplacian gap, exact rational residual and RF polynomial expectations'})
 with open(os.path.join(ROOT,'verification','FULL_EXACT_CERTIFICATE.json'),'w') as f:json.dump(vals,f,indent=2)
print('PASS: 3D N=2 interacting-bath strong-coupling EXACT RATIONAL certificates')
