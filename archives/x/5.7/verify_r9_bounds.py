#!/usr/bin/env python3
"""R9 exact rational refinements: electronic cutoff, cyclic control, pump box;
analytic two-resolution DC estimator demonstrated on exact/synthetic spectra.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import verify_r5 as R5
OUT=Path('results')
def main():
    gnd=json.loads((OUT/'r9_ground.json').read_text()); dyn=json.loads((OUT/'r9_ground_dynamics_certificate.json').read_text())
    # Rational upward enclosures of the previously certified inputs.
    p=F('0.000599'); a=F('0.028285'); b=F('0.04'); T=F(2); init=F('0.00007034'); assert p>gnd['initial_one_phonon_norm_bound'] and init>gnd['ground_state_distance_bound']; assert a*a>F(8,10000)
    q=b*(p*T+a*T*T/2); pe=b*b*(p*T*T/2+a*T**3/6); obs=pe+q*q/2
    # D has range [0,1/2], so normalized state difference costs <= 1/2 norm.
    # Keep the existing projected ODE observable error upper bounds conservatively.
    ode=F('0.00005360')+F('0.000001453'); assert F('0.00005360')>dyn['pump']['D_error_upper'] and F('0.000001453')>dyn['no_pump']['D_error_upper']
    center=F('0.0180226232087467'); err=2*obs+init+ode+F(1,10**14); lo=center-err; hi=center+err; assert lo>F('0.01776') and hi<F('0.01828')
    # Gaussian with sin^2 gate, J_*<=16, integral gate =1. tau>=.38,
    # |d_tau exp(-z^2/2tau^2)|<=2/(e tau)<=2 on range.
    da=F('0.0002'); dw=F('0.0005'); dtau=F('0.0002'); maxamp=F('0.43'); box_error=8*(da+maxamp*dw+2*maxamp*dtau); box_lo=lo-box_error; assert box_lo>F('.013')
    # Joint C,S spectral identity in exact rational invariant basis.
    z=R5.build_integer_data(); C=z['hc']; S=s.I*z['bs']; assert C*S==S*C and C**3==16*C and S**3==16*S and C*C==S*S
    r8=json.loads((OUT/'r8_bulk.json').read_text()); _,e_hi=map(F,r8['ground_root_interval']); W=-4+32*(F('0.2449288201493057')-F('0.000001'))-e_hi
    # V<=sqrt(20F), W<=4V+V^2. Certified lower decimal by monotonicity.
    Vlo=F('1.0262064'); assert 4*Vlo+Vlo**2<W
    fieldlo=Vlo**2/20; upper=F('1.70215080583352')
    # Two-resolution estimator cancels any zero atom exactly; eta-pair has -D at U.
    rows=[]
    for eta in map(F,('1','.5','.1','.05','.01')):
        D=F(1,2); U=F(8); S1=D/eta-D*eta/(eta*eta+U*U); S2=D/(2*eta)-D*2*eta/(4*eta*eta+U*U); k=3*eta*U*U/((4*eta*eta+U*U)*(eta*eta+U*U)); assert 2*S2-S1==-D*k
        # Synthetic regular f=1 on [0,1], D arbitrary; analytical comparison.
        reg=2*math.atan(1/(2*float(eta)))-math.atan(1/float(eta));rows.append(dict(eta=float(eta),eta_pair_estimator=float(-D*k),flat_regular_density_estimator=reg))
    out=dict(observable_cutoff_each=float(obs),initial_state_difference_bound_each=float(init/2),ode_observable_error_sum=float(ode),full_ground_D_difference_interval=[float(lo),float(hi)],robust_pump_box=dict(amplitude=[.4198,.4202],omega=[11.537814,11.538814],tau=[.3998,.4002],D_difference_lower=float(box_lo)),cyclic_control_lower=float(fieldlo),cyclic_control_lower_rational=str(fieldlo),unchanged_upper=float(upper),work_lower=float(W),two_resolution_examples=rows,all_assertions_passed=True)
    (OUT/'r9_bounds.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':main()
