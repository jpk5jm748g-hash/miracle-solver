"""Exact rational sufficient extra-model-error allowance; no assertion that the physical device meets it."""
from fractions import Fraction as F
from pathlib import Path
import math,json
root=Path(__file__).resolve().parents[1]
r=json.loads((root/'results/r37_uniform_budget.json').read_text())['reports'][-1]['summary']
def rootlo(x):
 n=10**25;return F(math.isqrt(x.numerator*n*n//x.denominator),n)
def roothi(x):return rootlo(x)+F(1,10**25)
def floor(x,n=10**12):return F(x.numerator*n//x.denominator,n)
eta=F(str(r['eta_lower']));e=F(str(r['e_upper']));alpha=rootlo(F(2))-e
# ||Snew-Sold|| <= 2 eps/[alpha(alpha-eps)].
target=F(99,100); margin=rootlo(eta)-roothi(target);assert margin>0
allow=floor(margin*alpha**2/(2+margin*alpha));assert 2*allow/(alpha*(alpha-allow))<=margin
D=json.loads((root/'results/r35_fem.json').read_text())['rows'][-1]['design'];rad=F(str(D['lead_radius_m']))-F(1,10**6);pi=F('3.141592653589793238462643383279');omega=2*pi*F('2345.1297')*rootlo(F(999,1000));zmin=omega*pi*rad*rad*rootlo(F(2500000000000))*F(99,100)
# If all additional physical error is a dimensional dynamic stiffness perturbation and Z is unchanged.
physical=floor(allow*zmin,10**6)
# continuum rotated coercivity κ=ell/sqrt(4+ell²) in K+zM energy norm.
ellmin=F(9,100000)*rootlo(F(999,1000));coerc=floor(ellmin/roothi(4+ellmin*ellmin));assert coerc>0
out={'scope':__doc__,'target_eta':str(target),'discrete_eta_lower':str(eta),'discrete_e_upper':str(e),'extra_normalized_matrix_error_allowance':str(allow),'extra_normalized_matrix_error_allowance_decimal':float(allow),'min_dimensional_radiation_stiffness_lower_N_m':float(floor(zmin,10**6)),'extra_dimensional_Q_error_allowance_N_m_same_Z':float(physical),'continuum_rotated_coercivity_lower':str(coerc),'note':'Additional-error allowance is a sufficient release requirement, NOT an enclosure of continuum discretization, contacts or material properties.'}
(root/'results/r37_release_budget.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
