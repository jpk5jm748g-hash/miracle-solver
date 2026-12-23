#!/usr/bin/env python3
"""Finite nuclear mass and contact matrix elements of the fixed 95-term trial.
The finite-mass ground interval is exact for the rounded mass ratio; contact
expectations are trial-state values, not certified exact-eigenstate contacts.
"""
from hylleraas_cert import *
M=F('7294.29954171')
rec=json.loads(Path('hylleraas_results.json').read_text())[-1]
ex=[tuple(a) for a in rec['exponents_s_u_t']];co=rec['coefficients_integer_common_scale_irrelevant']
f=sum(v*ss**i*uu**j*tt**k for (i,j,k),v in zip(ex,co));fp=dict_poly(f)
D1=lambda h:sp.diff(h,ss)+sp.diff(h,tt)-zeta*h
D2=lambda h:sp.diff(h,ss)-sp.diff(h,tt)-zeta*h
nuc=sp.expand(-(w*(D1(D1(f))+D2(D2(f)))+uu*(r1*r1+r2*r2-uu*uu)*D1(D2(f))+2*r2*uu*D1(f)+2*r1*uu*D2(f))/2)
H0=dict_poly(Hnum(f)); HM=dict_poly(Hnum(f)+nuc/M)
den=I(pmul(pmul(fp,fp),dict_poly(w)));E0=I(pmul(fp,H0))/den;EM=I(pmul(fp,HM))/den
Q=scale(norm_h2(HM),1/den); V=Q[1]-EM**2;assert EM>=E0 and V>=0 and EM<F(-5,2)
L=EM-V/(F(-5,2)-EM)
threshold=-2*M/(M+1);assert EM<threshold
# Integral of r^2 times squared coalescence polynomial.
r=sp.symbols('r')
def contact(p,rate):
    poly=sp.Poly(sp.expand(p*p),r)
    a=sum((F(v)*math.factorial(k+2)/rate**(k+3) for (k,),v in poly.terms()),F(0))/den
    return scale(inv(PI),a)
cN=contact(f.subs({ss:r,uu:r,tt:-r}),2*zeta)
cEE=contact(f.subs({ss:2*r,uu:0,tt:0}),4*zeta)
Ha_eV=2*F('3289841960250000')*F('6.62607015e-34')/F('1.602176634e-19')
out={'mass_ratio_exact':str(M),'ground_interval_Ha':[str(floor12(L)),str(ceil12(EM))],'ground_interval_decimal_Ha':[float(floor12(L)),float(ceil12(EM))],'variance_upper_Ha2':str(ceil12(V)),'trial_nuclear_kinetic_Ha':str(sp.N(sp.Rational((EM-E0).numerator,(EM-E0).denominator),18)),'ionization_interval_eV':[float((threshold-ceil12(EM))*Ha_eV),float((threshold-floor12(L))*Ha_eV)],'trial_nucleus_contact_per_electron_a0_minus3':float(sum(cN)/2),'trial_electron_electron_contact_a0_minus3':float(sum(cEE)/2),'scope':'point nucleus nonrelativistic; exact fixed mass and fixed trial; contact not eigenstate enclosure; no radiative terms'}
Path('helium_recoil_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
