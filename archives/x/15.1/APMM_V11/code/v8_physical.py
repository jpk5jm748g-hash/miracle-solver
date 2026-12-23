#!/usr/bin/env python3
"""Outward response/pulse estimates, mobile-Coulomb survival, segmented boundary, and resource bounds.
Radiative rates are finite-basis harmonic benchmarks or cited experimental upper limits, not calibrated manufacturing rates."""
import json,math
from mpmath import iv
from scipy.optimize import brentq
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data';iv.dps=45;I=iv.mpf

def val(a):return I(a).a
# Outward decimals from v8_spectral; inherited V7 Rayleigh/dilation upper.
R=I('1.4011');L=I('-1.284225');O=I('-1.137342');U=I('-1.17355')
# E_odd-E_g, second even spectral min--max, HVZ ionization threshold.
gap=O-U;evengap=L-I('.5')+1/R-U;ion=L+1/R-U
# Uniform 1.35--1.45 gap: lower of sector concavity envelopes versus inherited uniform upper.
ugap=I('-1.149165')-I('-1.17187');uion=I('.5945')
# verify uniform ionization bound by same R^2 concavity construction with conservative point lowers
rs=list(map(I,['1.35','1.4011','1.45']));ls=list(map(I,['-1.303173','-1.284225','-1.266637']));vs=[l+1/r for l,r in zip(ls,rs)]
ui=min((I(min(vs[i].a,vs[i+1].a))*(1+(rs[i+1]-rs[i])**2/(4*rs[i]**2))).a for i in range(2))
assert (I(ui)-I('-1.17187')).a>uion.b
# Entire-pulse Fourier upper by two nonstationary-phase integrations by parts, V7 waveform.
T=I('1990.3788741459691')/I('.024188843265857');wmax=I('.0095');c=I('.000145');A=iv.sqrt(2)*I('.02');wp=c*iv.pi/(2*T);wpp=c*iv.pi**2/T**2

def prob_first(g):
    d=g-wmax;assert d.a>0
    B=A*(4*iv.pi/(T*d*d)+6*wp/d**3+(2*T/iv.pi)*wpp/d**3+6*T/iv.pi*wp*wp/d**4)
    return B,B*B/g
response=[]
for label,g,b in [('central',gap,ion),('uniform',ugap,uion)]:
    four,p=prob_first(g);fouri,pi=prob_first(b)
    response.append(dict(scope=label,odd_gap_lower=str(g.a),ion_threshold_gap_lower=str(b.a),static_alpha_upper=str((2/g**2).b),alpha_at_omega_0095_upper=str((2/(g*g-wmax*wmax)).b),first_order_excitation_probability_coefficient_upper=str(p.b),first_order_ionization_probability_coefficient_upper=str(pi.b)))
# Uniform field survival, exact all-mobile internal Coulomb, any bound eigenstate. a.u.
M=I('1836.15267343');mobile=[]
for nn in (2,3):
    s=I(2)+nn/M;K=I(nn*nn) # Ne=2, total Z=nn, Coulomb virial and clamped attraction lower
    for duration in ('1','.5'):
        tau=I(duration);peak=I('.02');A0=peak*tau/iv.pi;area=A0*tau/2;bound=2*s*K*area**2
        mobile.append(dict(molecule='H2' if nn==2 else 'H3+',T_au=duration,T_as=str((tau*I('24.188843265857'))),peak_field_au='.02',leak_upper=str(bound.b),scope='pre-existing bound eigenstate survival; not synthesis'))
# Segmented ideal sphere; angular GEODESIC diameter h radians.
a=I('1e-4');r=a/2;d=a-r;G=I('18546400.832691755');seg=[]
for h in ('1e-2','1e-3','1e-4','1e-5'):
    hh=I(h);err=G*a*a*hh;E1=3*err/(2*d);E2=G*a**4*hh**2*(6*r/d**4+12*a*a/d**5)
    seg.append(dict(angular_cell_diameter_rad=h,pointwise_boundary_sampling_E_upper_Vm=str(E1.b),patch_average_boundary_E_upper_Vm=str(E2.b)))
# Quadratic internal energy on compact support at trap center; q in units of e gives eV.
loc=I('2e-10');internal=I(5)*G*loc**2/2
# Retrieved external finite-basis values, not an interval proof of rates.
raw=[json.loads(x[x.index('{'):]) for x in (D/'v8_github_h3_modes.log').read_text().splitlines() if 'Z {' in x]
records=[x for x in raw if x.get('kind')=='h3plus_modes'];assert len(records)==6
(D/'v8_github_h3_modes.json').write_text(json.dumps(dict(commit='a07cc2f11e03ee1c5aeb7f7d141869b44ccda246',run_id=46618652480,job_id=142542266120,status='success',environment=raw[0],records=records),indent=2))
fin=records[-1]['rows'][1];Ar=fin['harmonic_A_s'];wavenumber=fin['wavenumber_cm'];theta=1.438776877*wavenumber/300;therm=(1-math.exp(-theta))**2
# Experimental k_r upper in cited 11-33K setting; constant-density Poisson idealization.
kin=[]
for n in ('1e11','1e12','1e13','1e14'):
    k=I('2e-16')*I(n);kin.append(dict(density_cm3=n,hazard_upper_s_inv=str(k.b),T_for_99pct_lower_s=str((-iv.ln(I('.01'))/k).a)))
# Repeated renewal benchmark (independent stationary attempts). Optimize (t+tau)/(1-exp(-rate*t)).
renew=[]
for name,rate,overhead in [('binary_optimistic_ceiling',.02,1.),('harmonic_shear_decay',Ar,.001)]:
    x=brentq(lambda x:math.expm1(x)-x-rate*overhead,1e-10,20);t=x/rate;cost=(t+overhead)/(-math.expm1(-x));renew.append(dict(name=name,rate_s_inv=rate,overhead_s=overhead,optimum_attempt_s=t,attempt_success=-math.expm1(-x),expected_cycle_s_per_success=cost))
# Zero-error IID calibration only; finite samples cannot certify worst-history bounds.
cal=[]
for d in ('1e-12','1e-18','4e-20'):
    dd=I(d);n=iv.ln(I('.05'))/iv.ln(1-dd);cal.append(dict(error_target=d,required_zero_failure_samples_real=str(n)))
# independent final replacement channel ceiling for M cells; exact log identity.
last=[]
for M0 in (10**3,10**6,10**9,10**12):
    dd=1-iv.exp(iv.ln(1-I('1e-6'))/M0);last.append(dict(M=M0,maximum_independent_last_drift_for_all_success_1_minus_1e_6=str(dd)))
out=dict(response=response,second_even_gap_lower=str(evengap.a),temple_residual_needed_for_1e_6_Eh=str(iv.sqrt(I('1e-6')*evengap).a),mobile_survival=mobile,segmentation=seg,internal_quadrupole_bound_eV=str(internal.b),harmonic=dict(A_s_inv=Ar,lifetime_s=1/Ar,one_quantum_decay_time_1_minus_1e_6_s=-math.log(1e-6)/Ar,two_shear_thermal_ground_fraction_300K=therm,wavenumber_cm=wavenumber),binary_radiative_ceiling=kin,renewal=renew,calibration=cal,last_drift=last)
(D/'v8_physical.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
