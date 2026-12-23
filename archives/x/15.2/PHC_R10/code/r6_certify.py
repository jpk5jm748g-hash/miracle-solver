#!/usr/bin/env python3
"""R6 exact arithmetic certificate. Local continuum asymptotic; abstract paired-credit
resource allocation; literature-based scenario, not experimental certification.
No external numerical solver is invoked by this file.
"""
from fractions import Fraction as F
from pathlib import Path
import json, platform, sys
from r3_certify import PI, sq, interval, material, h, c0, NA, qe
OUT=Path(__file__).resolve().parents[1]/'verification'
def cube_upper(x,scale=10**25):
    assert x>=0
    lo,hi=0,1
    while F(hi,scale)**3<x:hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if F(mid,scale)**3<x:lo=mid
        else:hi=mid
    z=F(hi,scale);assert z**3>=x
    return z

def bounds_decimal(lo,hi,places=12):
    s=10**places
    low=F((lo*s).numerator//(lo*s).denominator,s)
    high=-F((-hi*s).numerator//(-hi*s).denominator,s)
    assert low<=lo<=hi<=high
    return {'outward_decimal':[float(low),float(high)],'exact_outward':[str(low),str(high)]}

# Slender tube: physical coordinates nm; local dielectric is nominal film data.
chi_re,chi_im,a,L=material('.62','2.081'); M=1/a
R,A,AB=F(12),F(4),F(8); k=2*PI[1]/F('520.9')
def f(t):return a/((t-L)**2+a*a)
fU,fZ,fC=f(F(1,3)),f(F(2,3)),f(F(1,2))
limits={'untwisted':fZ,'half_twist':(fU+fZ)/2,'full_twist':(fU+fZ)/2,'circular':fC}
assert fZ<fC<limits['half_twist']
# Explicit mathematical witness with tiny cross-section (NOT physically valid at atomic scales).
delta=F('1e-12'); b=F('1000000');assert b>=2*A and 2*delta*b<R
rv=cube_upper(3*PI[1]*R*delta**2*AB/2)
Bret=3*(k*rv)**2/4+(k*rv)**3/9
sqrtw=sq(1+2*delta*b/R)[1]; cut=2*sq(3*AB)[1]/b
rows=[]
for name,m in [('untwisted',0),('half_twist',1),('full_twist',2),('circular',0)]:
    # bound on ||r|| / sqrt(V) for actual plane wave, including two angular residual terms
    residual=k*delta*A+M*sqrtw*(cut+2*delta*b*(2*k*R+2*abs(m)+1)/(R-2*delta*b))+Bret*M
    eps=residual/a
    lo,hi=sq(limits[name]/a)
    outlo=a*max(F(0),lo-eps)**2; outhi=a*(hi+eps)**2
    rows.append((name,outlo,outhi,residual,eps))
assert rows[0][2]<rows[3][1]<rows[3][2]<min(rows[1][1],rows[2][1])

# Paired-credit allocation, independent ideal buffers (rates per incident eV).
B1=(F(3,10),F(1,10));B2=(F(1,20),F(7,20));E1,E2=F(5,2),F(2)
assert all(0<=z<=1 for z in (B1[0]*E1,B1[1]*E1,B2[0]*E2,B2[1]*E2))
w=(B2[1]-B2[0])/((B1[0]-B1[1])+(B2[1]-B2[0])); theta=(B2[1]-B1[1])/((B1[0]-B1[1])+(B2[1]-B2[0]));
be=w*B1[0]+(1-w)*B2[0];bh=w*B1[1]+(1-w)*B2[1];assert be==bh==F(1,5)
assert all(theta*v[0]+(1-theta)*v[1]==be for v in (B1,B2)); assert 0<w<1 and 0<theta<1
single=max(min(B1),min(B2));assert be==2*single
r=F(1,100); jl,jh=sq(r*r+r);jl-=r;jh-=r
S=lambda J:J+(J+r)/(1-J)
# enclosing efficiency by independent monotonic S, no rounding cancellation
eta=(F(3,2)*be*jl/S(jh), F(3,2)*be*jh/S(jl))
J=F(9,100); s=S(J);power=s/be; witness=F(3,2)*J/power
# consistent synthetic energy bookkeeping: a pair credit carries h_c=2 eV; J consumes one.
credit_energy=2*s; n=(J+r)/(1-J); assert s==J+n
assert power-credit_energy>=0 and power==(power-credit_energy)+2*n+2*J
assert eta[0]>=witness

# Literature case: reported transient peak is NOT necessarily first-injection probability.
# Only in a hypothetical one-shot model with that probability is the following ceiling justified.
g=F(237130)/NA; ep=h*c0/F('500e-9'); pref=g/(2*ep)
scenarios=[]
for d,mid,err in [('5.25',F(56,100),F(11,100)),('9.1',F(18,100),F(2,100))]:
    scenarios.append({'diameter_nm':d,'reported_initial_transfer_yield_and_error':[float(mid),float(err)],
     'hypothetical_ceiling_at_central_value':float(pref*mid),'hypothetical_ceiling_at_upper_reported_value':float(pref*(mid+err)),
     'exact_central':str(pref*mid),'exact_upper_reported_value':str(pref*(mid+err))})
# A fixed single-exponential transient admits arbitrary chemistry branch c/(c+l).
q=F(14,25);gamma=F(10,3)
for frac in [F(0),F(1,7),F(1,2),F(1)]:
    c=gamma*frac;l=gamma-c;assert c+l==gamma and q*c/gamma==q*frac

out={'scope':'Exact arithmetic for proved local continuum and ideal kinetic/optimization models; no real device efficiency or physical validity at the thin witness.',
'environment':{'python':sys.version,'platform':platform.platform()},
'slender_tube':{'lambda_nm':'520.9','ring_radius_nm':'12','base_semiaxes_nm':['4','2'],'delta':str(delta),'cutoff_b_nm_scaled':str(b),'rv_upper_nm':str(rv),'limits':{n:{'exact':str(v),'decimal':float(v)} for n,v in limits.items()},'finite_mathematical_witness':[{ 'shape':n,'Q':bounds_decimal(lo,hi),'residual_upper':float(rr),'polarization_error_upper':float(ep)} for n,lo,hi,rr,ep in rows]},
'paired_resource_allocation':{'channels_per_eV':[[str(x) for x in B1],[str(x) for x in B2]],'photon_energy_eV':[str(E1),str(E2)],'fraction_channel_1':str(w),'dual_theta':str(theta),'beta_optimal_per_eV':str(be),'best_single_per_eV':str(single),'global_reactor_efficiency':bounds_decimal(*eta),'best_single_reactor_efficiency':bounds_decimal(eta[0]/2,eta[1]/2),'feasible_witness_efficiency':str(witness),'feasible_witness_decimal':float(witness),'energy_residual':'0'},
'interface_scenarios':{'source_doi':'10.1021/acs.nanolett.4c06154','wavelength_nm':500,'photon_energy_eV':float(ep/qe),'unit_pair_Gibbs_factor':float(pref),'scenario_not_device_bound':scenarios,'note':'Reported values are initial transient population estimates, not automatically total first-injection incidence. No confidence level or rigorous interval assumed. Conditional example only.'}}
(OUT/'r6_exact.json').write_text(json.dumps(out,indent=2)+'\n')
print('limits',[(n,float(v)) for n,v in limits.items()]);print('finite witness',[(n,float(lo),float(hi)) for n,lo,hi,_,_ in rows]);print('mix w/theta/beta',w,theta,be,'eta',list(map(float,eta)),'witness',float(witness));print('hypothetical interface ceilings',[(v['diameter_nm'],v['hypothetical_ceiling_at_central_value'],v['hypothetical_ceiling_at_upper_reported_value']) for v in scenarios]);print('PASS: exact rational R6 calculations in stated model domains')
