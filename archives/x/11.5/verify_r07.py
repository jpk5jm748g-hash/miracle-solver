"""R07 local independent arithmetic checks. No experimental or solver data."""
from fractions import Fraction as F
from pathlib import Path
import json, sys, math, platform
import numpy as np
ROOT=Path(__file__).resolve().parent

def cap_V(x):
    return 6*x*(28*x-23)/((4*x-5)*(4*x+15))
def cap_deriv(x):
    return 18*(496*x*x-1400*x+575)/((4*x-5)**2*(4*x+15)**2)
eta=F(3,5); loss=1-eta; M=F(1); A=loss*M
lo,hi=F(1,4),F(1,2)
assert cap_deriv(lo)>0 and cap_deriv(hi)<0
for _ in range(100):
    m=(lo+hi)/2
    if cap_deriv(m)>0:lo=m
    else:hi=m
m=(lo+hi)/2
v=cap_V(m)
# Concavity: tangent at m is an upper bound on the interval; outside excluded by derivative signs.
vhi=v+abs(cap_deriv(m))*(hi-lo)/2
B=M/(eta*loss); v_target=eta**2*B*F(5,11) # unconstrained equal-weight phase fraction
assert vhi<v_target
cost=lambda vv:A*(1/(B-vv/eta**2)+1/(4*vv))
assert cost(vhi)<=cost(v)
# Cross-check conditional variance for actual number distribution at x=m.
p=[m,1-2*m,m]; vm=F(0); classical_loss=F(0)
for l in range(3):
    w=[p[n]*math.comb(n,l)*eta**(n-l)*loss**l for n in range(l,3)]
    P=sum(w); avg=sum(w[j]*j for j in range(len(w)))/P
    vm+=sum(w[j]*(j-avg)**2 for j in range(len(w)))
    derivP=sum(w[j]*(j/eta-l/loss) for j in range(len(w)))
    classical_loss+=derivP**2/P
assert vm==v and classical_loss==B-v/eta**2
peak={'eta':str(eta),'mean_signal':str(M),'hard_peak':2,'p0_p2_bracket':[str(lo),str(hi)],'p0_p2':float(m),'p1':float(1-2*m),'V_bracket':[float(v),float(vhi)],'exact_V_bracket_width':str(vhi-v),'I_eta':float(B-v/eta**2),'I_phi':float(4*v),'dose_weighted_cost_lower':float(cost(vhi)),'dose_weighted_cost_upper':float(cost(v)),'exact_cost_width':str(cost(v)-cost(vhi)),'unrestricted_cost':float(F(121,375)),'relative_penalty':float(cost(v)/F(121,375)-1)}
# Maxwell: dimensionless k=1, object lies in radius 1, volume >=1; example V=1.
# Truncated kernel radius 3, period 8. chi=3+4i. Inverse loss alpha=4/25.
k=F(1); R=F(1); Rcut=F(3); period=F(8); V=F(1)
assert 2*R<Rcut<period-2*R
alpha=F(4,25); b=F(1,5)
G=k*k*Rcut*Rcut/2+2+k*Rcut; Bnorm=b+G
forward=alpha*V/Bnorm**2
# Exact rational unit directions: s,d=(cos(theta), +/-sin(theta),0).
t=F(1,40000); sine=2*t/(1+t*t); cosine=(1-t*t)/(1+t*t)
assert sine*sine+cosine*cosine==1
q=2*sine; lower=forward-k*R*V*q/alpha
assert lower>0
spacing=F(1,10); extent=F(1); assert 2*k*q*extent<1
# |exp(iu)-1|>=|u|/2 for |u|<=1
point_sep=lower*k*q*spacing/2
cap_radius=F(1,10**12); Rtotal=F(3) # object translated by a in [-1,1]^3; norm <=1+sqrt3<3
cap_err=(2+k*Rtotal)*V/alpha*cap_radius
cap_sep=point_sep-2*cap_err
assert cap_sep>0
noise=F(1,10**9); assert 2*noise<cap_sep
maxwell={'k':str(k),'support_radius':str(R),'volume':str(V),'chi':[3,4],'alpha':str(alpha),'green_norm_upper':str(G),'B_norm_upper':str(Bnorm),'forward_amplitude_lower':float(forward),'direction_chord':float(q),'off_forward_amplitude_lower':float(lower),'translation_grid_spacing':float(spacing),'translation_grid_count':21**3,'point_pair_separation_lower':float(point_sep),'cap_radius_chord':float(cap_radius),'cap_averaging_error_upper':float(cap_err),'cap_pair_separation_lower':float(cap_sep),'allowed_data_noise_per_complex_coordinate':float(noise),'units':'normalized polarization volume amplitude, not registered photons; analytic bounds, no field solver or experimental data'}
# Non-Markov memory: rational amplitudes and exact norm / outcome arithmetic.
# q is survival of stored excitation before second swap, sqrt(q)=9/10.
r=F(9,10); S=(1+r)**2/4; absorption=(1-r*r)/2; bright=(1-r)**2/4
assert S+absorption+bright==1
memory={'memory_amplitude_survival':str(r),'dark_success':str(S),'irreversible_absorption':str(absorption),'bright':str(bright),'fresh_bath_dark_success':'1/4','fresh_bath_absorption':'1/2','lossless_memory_dark_success':'1','lossless_final_absorption':'0','lossless_midway_excitation':'1/2'}
# Frame dose tail under hard one-photon pulse qualification, including clear pixel crosstalk.
s=F(502429751,10**9); a=F(7817,500000); c=F(1,10000); P=4096; Rshot=28; K=3
z_candidates=[F(i,100) for i in range(101,201)]
# For each rational z, certify minimum integer tail count using exact comparisons.
# Fast floating estimates locate candidate, exact powers prove the two neighboring inequalities.
def tail_bound(opaque,delta):
    def spec(z):
        rr=1-(a/s)*(z-1); assert rr>0
        return rr,1+c*(z-1)
    def logmgf(z):
        rr,cc=spec(z);return -K*opaque*math.log(float(rr))+Rshot*(P-opaque)*math.log(float(cc))
    def n_est(z):return math.ceil((logmgf(z)-math.log(float(delta)))/math.log(float(z)))
    z=min(z_candidates,key=n_est); rr,cc=spec(z); n=n_est(z)
    mgf=cc**(Rshot*(P-opaque))/rr**(K*opaque)
    while mgf>delta*z**n:n+=1
    while n>0 and mgf<=delta*z**(n-1):n-=1
    assert mgf<=delta*z**n and mgf>delta*z**(n-1)
    # check all opaque is worst if each opaque per-pixel factor dominates clear factor
    assert rr**(-K)>=cc**Rshot
    return {'opaque_pixels_bound':opaque,'z':str(z),'r':str(rr),'tail_event':'A_total >= '+str(n),'tail_count':n,'safe_count':n-1,'risk_upper':float(mgf/z**n),'delta':str(delta),'clear_count_for_fixed_opaque':P-opaque,'exact_certificate':'r^(-3*O)*(1+c*(z-1))^(28*(P-O)) <= delta*z^n'}
dose={'hard_single_photon_required':True,'s':str(s),'a':str(a),'clear_crosstalk_a':str(c),'all_pixels_worst_case':tail_bound(P,F(1,1000)),'at_most_888_opaque':tail_bound(888,F(1,1000)),'R06_expected_only_bad_pulses_bound':str(P*Rshot*F(1,5000))}
results={'environment':{'python':sys.version,'numpy':np.__version__,'platform':platform.platform()},'hard_peak_joint_estimation':peak,'free_space_maxwell':maxwell,'memory_echo':memory,'frame_dose':dose,'status':'All exact arithmetic assertions passed. No external professional solver or experimental data.'}
(ROOT/'r07_results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2));print('PASS')
