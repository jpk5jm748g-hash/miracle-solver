#!/usr/bin/env python3
"""Use prior V8 optical interval integration, tighter Navier maximum-norm bound,
and fixed-bias contact-temperature enclosure. No physical material claim.
"""
from fractions import Fraction as F
from pathlib import Path
import json, sys, numpy as np
import certify_tpv_v8 as o
from certify_qs_v4 import D,U,pair,add,sub,mul
from mpmath import iv
ROOT=Path(__file__).resolve().parent
ns={'__file__':str(ROOT/'integrate_tpv_support_v8.py')}
# only replace conservative plate inverse bound. All other geometry inputs unchanged.
src=(ROOT/'integrate_tpv_support_v8.py').read_text().split('# For all P_rad20')[0].replace('36*D','180*D')
exec(compile(src,'geometry_v10','exec'),ns)
box,fscale,candidate=ns['box'],ns['fscale'],ns['candidate']
I=lambda x:iv.mpf(str(x)); exact=lambda f:iv.mpf(f.numerator)/f.denominator
ne=int(sys.argv[1]) if len(sys.argv)>1 else 4096
nu=int(sys.argv[2]) if len(sys.argv)>2 else 4096
spectrum=o.setup(ne,nu);W,tail=o.spectrum(spectrum,'.50','.03');opt=o.Opt(spectrum,W)
V=F(225,1000);vr=exact(V);P,dP,Q,J,nr=opt.at('0.225')
# P is net optical output at 20nm, includes diode and aux. Recover VJ.
J=vr*J
jlo,jhi=pair(J);qlo,qhi=pair(Q);nrlo,nrhi=pair(vr*nr)
# exact rationals from outward float endpoints.
jl,jh,ql,qh,nl,nh=map(F,[jlo,jhi,qlo,qhi,nrlo,nrhi])
# Each candidate evaluated in Fraction arithmetic. Existing candidate is a geometry filter;
# compute objective using V10 fixed-bias intervals not its old V8 performance fields.
def evaluate(w):
    s,f,L=w['scale'],w['active_fraction'],w['leak_W_m2']
    pL=s*jl-f*nh-500;pU=s*jh-f*nl-500;qL=s*ql+L;qU=s*qh+L
    if pL<=0:return None
    return pL/qU,pU/qL,pL,pU,qL,qU
best=None;upper=F(0);N=3000;count=0
for i in range(N):
    a=F(10)+F(i,100);b=a+F(1,100);g=box(a,b)
    if g['bl']>ns['db'] or g['lu']<ns['lmin'] or g['fl']/(4*ns['w']**2)>ns['sigma'] or 1-g['fb']>ns['cap']:continue
    fa,sa=fscale(a);fb,sb=fscale(b);Llo=4*ns['w']**2*ns['kap']*ns['dt']/(g['lu']*g['Pb']**2)
    # Fractional upper bound via independent denominator, or signed bisection below.
    # For positive power, eta increases with s; use s upper simultaneously, f lower, leak lower.
    upper=max(upper,max(F(0),(sa*jh-fa*nl-500)/(sa*ql+Llo)))
    w=candidate((a+b)/2)
    if w:
        count+=1;ev=evaluate(w)
        if ev and (best is None or ev[0]>best[0][0]):best=(ev,w)
assert best is not None
(ev,w)=best;assert ev[0]<=upper
s,f,L=map(exact,[w['scale'],w['active_fraction'],w['leak_W_m2']]);G=L/700
smax=exact(w['active_fraction']*(F(20)/w['x'])**2)
# Contact model at fixed bias. Temperatures are bounded in box [1000-dh,1000]x[300,300+dc].
# Both heat flows scale with same prescribed worst-gap spectrum; diode formula evaluated at actual Tc.
# The uniform envelope below covers fixed nonuniform gaps within the local proximity model.
# Use C*sum interval products. Derivative enclosures n(1+n)*(E-mu)/(k_B T^2).
E=opt.E;B=opt.base;C=o.C;ep=opt.xs
Epair=E;Ediff=sub(E,pair(vr))
def bose(T,mu):return opt.bose(str(mu),T)
def integ(vals):return C*o.interval_pair(o.weighted_sum(B,vals))
def endpoint(Th,Tc,scale=None):
    scale=s if scale is None else scale
    diff=sub(bose(Th,'0'),bose(Tc,'0.225'))
    jr=integ(diff);qr=integ(mul(Epair,diff));n=o.J0*(iv.exp(vr/(o.nide*o.kbe*Tc))-1)
    P=scale*vr*jr-f*vr*n-500; Qh=scale*qr+G*(Th-Tc);Qc=scale*integ(mul(Ediff,diff))+G*(Th-Tc)+f*vr*n+500
    return P,Qh,Qc
p0,q0,c0=endpoint(1000,300)
# Bound derivatives in rectangular T box by separately maximizing numerator n, E and 1/T^2.
# All exact band gaps positive, use interval arithmetic for weighted derivatives.
def dbose(Tlo,Thi,mu):
    N=bose(Thi,mu);return mul(mul(N,add((1.,1.),N)),mul(sub(Epair,pair(I(mu))),pair(1/(o.kbe*Tlo*Tlo))))
def calc(dh,dc,uniform=False):
    # Heat-flow and derivative upper bounds use largest optical scale for all gaps.
    sm=smax if uniform else s
    _,q0,c0=endpoint(1000,300,sm)
    th=1000-dh;tc=300+dc
    # Per-energy net transfer >=0 throughout box if V <= Eg*(1-Tc/Th).
    assert (o.Eg*(1-I(tc)/th)-vr).a>0
    hot= dbose(th,1000,'0');cold=dbose(300,tc,'0.225')
    ah=sm*integ(mul(Epair,hot))+G;ac=sm*integ(mul(Epair,cold))+G
    bh=sm*integ(mul(Ediff,hot))+G;bc=sm*integ(mul(Ediff,cold))+G
    # Qc contains +f*V*Jnr; derivative negative in stipulated diode formula.
    bnr=f*vr*o.J0*iv.exp(vr/(o.nide*o.kbe*300))*vr/(o.nide*o.kbe*300**2)
    bc+=bnr
    # H,C flows each monotone; maxima at hot=1000,cold=300; minima opposite.
    p1,q1,c1=endpoint(th,tc)
    assert q1.a>0 and c1.a>0
    rh=I(dh)/q0.b;rc=I(dc)/c0.b
    # self-map for any Rh<=rh, Rc<=rc; contraction in max norm.
    K=max(pair(rh*(ah+ac))[1],pair(rc*(bh+bc))[1]);assert K<1
    # P lower: radiation min at th,tc; recombination max at Tc=300.
    diff=sub(bose(th,'0'),bose(tc,'0.225'));j1=integ(diff)
    diode=o.J0*(iv.exp(vr/(o.nide*o.kbe*300))-1)
    pl=s*vr*j1-f*vr*diode-500
    # Signed target residual uses positive (V-.14 E) over entire band.
    coef=sub(pair(vr),mul(pair(I('.14')),Epair));assert np.all(coef[0]>0)
    optical=s*integ(mul(coef,diff))
    margin=optical-f*vr*diode-500-I('.14')*G*700
    # For attenuation of the same positive spectrum by at most eps pointwise,
    # the loss of the signed residual is at most eps times the upper integral.
    eps=max(0.,pair(margin/optical.b)[0])
    # ordinary conservative efficiency from P lower and nominal Q upper, strengthened by residual.
    eta=pl/q0.b
    return dict(uniform_scale_envelope=uniform,dh_K=dh,dc_K=dc,Rh_max_m2K_W=pair(rh)[0],Rc_max_m2K_W=pair(rc)[0],contraction_upper=K,heat_h_nominal_interval=list(pair(q0)),heat_c_nominal_interval=list(pair(c0)),power_lower=pair(pl)[0],efficiency_lower=pair(eta)[0],target_14pct_signed_margin_lower_W_m2=pair(margin)[0],target_14pct_guaranteed=margin.a>=0,relative_optical_attenuation_budget_lower=eps)
contacts=[calc(d,d) for d in (1,2,3,5,10)]
uniform=[calc(d,d,True) for d in (1,2,3,5,10)]
out={'scope':'V8 nine-family winner only, fixed bias 0.225 V; improved ideal Navier plate geometry; local QS spectrum at worst gap; actual 3D frame and material still unverified.', 'energy_bins':ne+2,'transverse_bins':nu,'k_tail_upper':tail,'geometry_cells':N,'feasible_midpoints':count,'fixed_bias_efficiency_interval':[float(D(float(ev[0]))),float(U(float(upper)))],'witness_power_W_m2':[float(ev[2]),float(ev[3])],'witness_heat_W_m2':[float(ev[4]),float(ev[5])],'witness_geometry':{k:float(v) for k,v in w.items() if k not in ['power_lower_W_m2','heat_upper_W_m2','eff_lower','exergy_eff_lower']},'contact_certificates':contacts,'uniform_gap_contact_certificates':uniform,'optical_scale_interval':[pair(s)[0],pair(smax)[1]],'fixed_bias_efficiency_exact':[str(ev[0]),str(upper)]}
(ROOT/'v10_contact.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
