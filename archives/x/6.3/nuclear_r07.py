#!/usr/bin/env python3
"""Point-to-extended nuclear Coulomb comparison: exact interval arithmetic.
An illustrative uniform sphere is NOT used to infer the actual nuclear profile.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from gaussian_helium import PI,scale,mul,inv,add
from observables_r03 import ru,rl,outward

def run():
 o=json.loads(Path('observables_r06_results.json').read_text());b=json.loads(Path('vector_tail_r05_results.json').read_text());CN=tuple(map(F,o['contact_nuclear_exact']));BN=F(b['laplacian_true_norm_upper']);UN=F(o['nuclear_trace_upper']);M=F('7294.29954171');Z=F(2);r=F('1.6785')/F('52917.7210544');conv=2*F('3289841960250000')/10**6
 # Exact radius-only upper bound on full nonrelativistic shift for any nonnegative spherical charge distribution.
 k=scale(PI,2*Z*r*r/3*conv);neutral=mul(k,scale(CN,2));fullN=mul(k,(F(0),2*UN*UN))
 mu=M/(M+1);Ci=scale(inv(PI),(mu*Z)**3);ionic=mul(k,Ci);fullI=(F(0),ionic[1]) # ion point density is decreasing
 # Uniform sphere of radius sqrt(5/3) r: radial moments = 3R^p/(p+3).
 R=ru(F(5,3))*r;M52=F(6,11)*R*R*ru(R);M3=R**3/2
 # Hölder trace |n(x)-n(0)| <= 2 sqrt(CN)*BN sqrt(r/(4 pi)) + BN² r/(4 pi).
 A=2*ru(CN[1])*BN/rl(4*PI[0]);B=BN*BN/(4*PI[0]);errN=2*4*PI[1]*Z*(A*M52/F(35,4)+B*M3/12)*conv
 # Ion exact exponential density Lipschitz constant 2mu Z Ci, first-order contact always overestimates.
 errI=4*PI[1]*Z*(2*mu*Z*Ci[1])*M3/12*conv
 N=(max(F(0),neutral[0]-errN),neutral[1]+errN);I=(max(F(0),ionic[0]-errI),ionic[1]);shift=(I[0]-N[1],I[1]-N[0]);full=( -fullN[1],fullI[1])
 out={'radius_fm':'1.6785','a0_fm':'52917.7210544','neutral_contact_MHz':outward(*neutral),'ionic_contact_MHz':outward(*ionic),'all_spherical_positive_charge_full_neutral_NR_shift_MHz':outward(*fullN),'all_spherical_positive_charge_full_ionization_NR_shift_MHz':outward(*full),'uniform_sphere_neutral_first_order_MHz':outward(*N),'uniform_sphere_ion_first_order_MHz':outward(*I),'uniform_sphere_ionization_first_order_MHz':outward(*shift),'neutral_first_order_contact_remainder_upper_MHz':str(errN),'ionic_first_order_contact_remainder_upper_MHz':str(errI),'scope':'central radius and rounded point-Coulomb inputs; full nonrelativistic bound from positive potential and variational principle; uniform sphere first-order expectation is an illustrative charge profile, not actual nuclear structure, no polarizability or relativistic terms'}
 Path('nuclear_r07_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:[float(F(x)) for x in v] if isinstance(v,list) else (float(F(v)) if k.endswith('_upper_MHz') else v) for k,v in out.items()},flush=True)
if __name__=='__main__':run()
