"""Directed-decimal certificate of V13's zero-field, no-diffusion characteristic model.
Stored decimal reference inputs are treated as exact; not a certificate of physical kinetics.
Python Decimal exp/ln are correctly rounded (ROUND_HALF_EVEN); adjacent numbers enclose
those values. Basic arithmetic uses FLOOR and CEILING. Midpoint time and phase errors
are bounded analytically and separately, not estimated from refinement.
"""
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import json, sys, time
ROOT=Path(__file__).resolve().parents[1]
lo=Context(prec=40,rounding=ROUND_FLOOR); hi=Context(prec=40,rounding=ROUND_CEILING); ne=Context(prec=40,rounding=ROUND_HALF_EVEN)
class IV:
    def __init__(self,a,b=None): self.a=D(a);self.b=D(a if b is None else b)
    def __add__(self,o): return IV(lo.add(self.a,o.a),hi.add(self.b,o.b))
    def __sub__(self,o): return IV(lo.subtract(self.a,o.b),hi.subtract(self.b,o.a))
    def __mul__(self,o):
        assert self.a>=0 and o.a>=0
        return IV(lo.multiply(self.a,o.a),hi.multiply(self.b,o.b))
    def __truediv__(self,o):
        assert self.a>=0 and o.a>0
        return IV(lo.divide(self.a,o.b),hi.divide(self.b,o.a))
    def neg(self):return IV(self.b.copy_negate(),self.a.copy_negate())
    def exp(self):return IV(ne.next_minus(ne.exp(self.a)),ne.next_plus(ne.exp(self.b)))
    def ln(self):
        assert self.a>0
        return IV(ne.next_minus(ne.ln(self.a)),ne.next_plus(ne.ln(self.b)))
    def s(self):return [str(self.a),str(self.b)]
    def cap0(self):return IV(max(D(0),self.a),max(D(0),self.b))
    def sq(self):return self*self
ZERO=IV(0);ONE=IV(1)
def v(x):
    if isinstance(x,F):return IV(x.numerator)/IV(x.denominator)
    return IV(str(x))
def mid(x): return float((x.a+x.b)/2)
# Monotone rational map; evaluating each endpoint separately prevents dependency blowup.
def logistic(w):
    return IV(lo.divide(w.a,hi.add(D(1),w.a)),hi.divide(w.b,lo.add(D(1),w.b)))

d=json.loads((ROOT/'data/design_v13.json').read_text(),parse_float=str)
r=json.loads((ROOT/'results/digital_twin_v13.json').read_text(),parse_float=str)
g=d['geometry'];o=d['optical'];c=d['chemistry'];geo=r['geometry'];T=F(d['simulation']['duration_s']);per=F(geo['residence_s']);frac=F(g['illuminated_fraction']);protected=F(g['protected_fraction'])
C0=v(c['initial_parent_mol_m3']);beta=v(o['absorption_m2_mol_assumed'])*v(o['path_m']);K=v(o['photolysis_probability_assumed'])*v(o['incident_power_W'])/(v(geo['photon_J_mol'])*v(geo['volume_mL'])*v('0.000001')*v(frac));z=v(c['product_destruction_s_inv_assumed']);h=v(c['product_recovery_s_inv_assumed']);capture=v(c['branch_capture_assumed']);S0=v(F(17623,28288));branch=capture*S0;bk=beta*K
w0=(beta*C0).exp()-ONE
qmax=K*logistic(w0)
# Exact-model Jensen upper bound on conversion for the uniform starting phase.
convmax=ONE-(ONE+w0*(bk*v(T*frac)).neg().exp()).ln()/(beta*C0)
# For k/|A| perturbed by the inherited cycle-averaged pressure law, dY/d(log k)<=1/2;
# I0(x)<=exp(x*x/4), and amplitude <= sqrt(2)*RMS cap.
# Use 2 directly rather than round a square root.
Rgas=v('8.31446261815324'); temp=v(d['solvent']['T_K']);pa=v(d['acoustic']['peak_local_rms_pressure_Pa']);av=v(c['activation_volume_m3_mol_assumed']);gain=(av*pa/(Rgas*temp)).sq()/v(4)
# x^2/8=(sqrt(2)*v_act*p_rms/RT)^2/8 = (v_act*p_rms/RT)^2/4.
N=int(sys.argv[1]) if len(sys.argv)>1 else 2048;M=int(sys.argv[2]) if len(sys.argv)>2 else 4
bounds=[F(0),frac,F(1)-protected,F(1)]
@lru_cache(maxsize=None)
def light_factors(dt):
    ds=v(dt); panel=v(dt/M);decay=(z*ds).neg().exp();advance=(bk*ds).neg().exp();pairs=[]
    for j in range(M):
        t=dt*F(2*j+1,2*M)
        pairs.append(((bk*v(t)).neg().exp(),(z*v(dt-t)).neg().exp()))
    return decay,advance,panel,pairs
@lru_cache(maxsize=None)
def recover_factor(dt):return (h*v(dt)).neg().exp()

def parcel(phase):
    # Event times and phases are exact fractions of the stored decimal period.
    rem=T;zone=next(j for j in range(3) if bounds[j]<=phase<bounds[j+1]);dt_to=(bounds[zone+1]-phase)*per
    w=w0;P=ZERO;Y=ZERO;count=0
    while rem>0:
        dt=min(rem,dt_to)
        if zone==0:
            decay,advance,panel,pairs=light_factors(dt)
            acc=ZERO
            for x,y in pairs: acc=acc+logistic(w*x)*y
            P=P*decay+branch*K*panel*acc;w=w*advance
        elif zone==2:
            a=recover_factor(dt);Y=Y+P*(ONE-a);P=P*a
        rem-=dt;count+=1
        if rem==0:break
        zone=(zone+1)%3;dt_to=(bounds[zone+1]-bounds[zone])*per
    assert count<1000
    return Y/C0
start=time.monotonic();total=ZERO;minsample=D(1);maxsample=D(0)
for j in range(N):
    y=parcel(F(2*j+1,2*N));total=total+y
    minsample=min(minsample,y.a);maxsample=max(maxsample,y.b)
mean=total/v(N)
# Midpoint second-derivative bound for f=q(s)exp[-z(dt-s)]. q'=-bk*q(1-q/K),
# |q''|<=bk^2*qmax. Sum source integration errors using substochastic recovery.
max_light=v(frac*per);total_light=v(frac*(T+per));
quad=branch*qmax*(z+bk).sq()*max_light.sq()*total_light/(v(24*M*M)*C0)
# Phase shift Lipschitz by TV contraction of nonlinear monotone transfer dynamics.
phaseL=v(per)*(qmax/C0+h);phaseerr=phaseL/v(4*N)
err=quad+phaseerr
lower=lo.subtract(mean.a,err.b);upper=hi.add(mean.b,err.b)
# For any local quasi-static field and averaged pressure in the V13 class, the
# product equation is order-preserving in its source. Difference <= c * gain * conversion.
add=capture*gain*convmax
print('samples',N,'panels',M,'duration_s',time.monotonic()-start,flush=True)
res={'scope':'No-diffusion characteristic, fixed reference decimal inputs, uniform starting phase. Quasi-static reaction branch only; not within-pair arbitrary waveforms or actual chemical kinetics.', 'phase_samples':N,'midpoint_panels_per_illuminated_event':M,'directed_rounding_precision_digits':40,'phase_lipschitz_upper':str(phaseL.b),'sample_mean_midpoint_enclosure':mean.s(),'time_quadrature_error_upper':str(quad.b),'phase_quadrature_error_upper':str(phaseerr.b),'zero_field_no_sound_yield_enclosure':[str(lower),str(upper)], 'uniform_phase_conversion_upper_enclosure':convmax.s(), 'all_time_asymptotic_branch_ceiling_no_sound':branch.s(), 'finite_time_ceiling_no_sound':(branch*convmax).s(), 'pressure_spin_gain_upper':str(gain.b),'pressure_recovery_gain_upper':str(add.b),'quasistatic_control_optimum_enclosure':[str(lower),str(hi.add(upper,add.b))], 'min_max_approx_parcel_samples':[str(minsample),str(maxsample)], 'exact_input_convention':'Stored decimal values, including computed geometry and photon energy, treated as specified exact model inputs. No interval physical input uncertainty.'}
ref=float(json.loads((ROOT/'results/transport_audit_v13.json').read_text())['zero_field']['yield_fraction']);assert float(lower)<ref<float(upper)
(ROOT/'results/transport_certificate_v14.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
