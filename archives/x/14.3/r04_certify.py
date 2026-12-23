"""Outward interval certificate for the R03 continuous ray/heat model.
All input constants are decimal strings (matching R03 certificate), no sampled material data.
The scalar optical integral is enclosed on complete quarter-square cells and all z.
"""
from mpmath import iv
from pathlib import Path
import json, sys, platform, mpmath
iv.dps=45
v=iv.mpf
k=v('8.617333262145e-5'); d=v('.035'); Ep=v('1.215'); Ef=v('1.24125')
q=v('.999'); e=v('.9'); eta=q*e/(1-q*(1-e)); g=eta*Ef/Ep-1
qe=v('1.602176634e-19'); Is0=Ep*qe/v('1e-27')
a=v('.024'); w=v('.0072'); ell=v('.005'); kap=v('5'); b=v('.02'); m=v('.003')
V=a*a*ell; S=2*a*a+4*a*ell; sig=v('5.670374419e-8'); eps=v('.01'); G=v('1e-5'); load=v('.001'); Th=v('300')
def p(T): return 1/(1+iv.exp(d/(k*T)))
def coeff(T): return 200*p(T), Is0/(1+p(T))
def H(T): return (load+G*(Th-T))/S+eps*sig*(Th**4-T**4)
def lower(x):return x.a
def upper(x):return x.b
def out(x):return [str(x.a),str(x.b)]
def envelope_integral(T,P,N=128):
    ar,Is=coeff(T); imax=2*P/(iv.pi*w*w); peak=Is*(iv.sqrt(g*ar/b)-1)
    peakq=b*Is*(iv.sqrt(g*ar/b)-1)**2
    f=[iv.exp(-2*(a*i/(2*N*w))**2) for i in range(N+1)]
    att=iv.exp(-(ar+b)*ell)
    def Q(I):return I*(g*ar/(1+I/Is)-b)
    Lsum=v(0); Usum=v(0)
    for i in range(N):
        for j in range(N):
            lo=(imax*f[i+1]*f[j+1]*att).a; hi=(imax*f[i]*f[j]).b
            qlo=Q(lo); qhi=Q(hi)
            Lsum+=min(qlo.a,qhi.a)
            if hi<=peak.a: Usum+=qhi.b
            elif lo>=peak.b: Usum+=qlo.b
            else: Usum+=peakq.b
    return iv.mpf([(Lsum*V/N**2).a,(Usum*V/N**2).b])-H(T)*S

def erfpos(x):
    # alternating Taylor, |x|^2<=6, term ratio <1 after n>=6;
    # partial sums at n=100 and 101 enclose the positive erf.
    term=x; total=term
    for n in range(1,102):
        term=-term*x*x*(2*n-1)/(n*(2*n+1)); total+=term
        if n==100: even=total
    return 2/iv.sqrt(iv.pi)*iv.mpf([total.a,even.b])

# Symmetric reference source has even transverse cosine indices. Factor 1/16
# in the Fourier sum, and use rho=a/(2*ell). The n_z=0 shell bound is
# 8 sum j^-3 <=10 (sum first two terms and integral from 2).
# nonzero n_z terms <=2[rho^-4*(4/3)+4*rho^-2*2+2*pi*rho^-3*(3/2)].
# Integral test sum n^-s <=1+1/(s-1).
rho=a/(2*ell)
sum_bound=(10+2*(v(4)/3/rho**4+8/rho**2+3*iv.pi/rho**3))/16
assert sum_bound < v(".89")
band_lo=v(77); band_hi=v(80); pl=p(band_lo); ph=p(band_hi)
pmin=d/k/band_hi**2*pl*(1-ph); pmax=d/k/band_lo**2*ph*(1-pl); amax=200*ph; hmax=amax+b
R=(pmax/pmin)*(1+ph)**2*iv.exp(hmax*ell)
theta=ell*(g*amax+b)*R/g
assert theta < v('.015')
Tlo=v('78.02'); Thi=v('78.12'); delta=v('.10')
# Maximum cooling density at highest reference T, nonnegative throughout reference range.
arH,IsH=coeff(Thi); arL,IsL=coeff(Tlo)
qmax=b*IsH*(iv.sqrt(g*arH/b)-1)**2
assert qmax<v(14100)
# Bound source variance by Popoviciu; H is decreasing. Bound mean-zero quadratic lift.
B=(a/iv.pi)**2/kap*iv.sqrt(sum_bound)*qmax/2+H(Tlo)/kap*(2*a+ell)/6
assert B < v('.09')
assert delta-B>theta*(delta+B)
assert Tlo-delta-B>band_lo and Thi+delta+B<band_hi
beta=erfpos(a/(iv.sqrt(2)*w))**2
results={"environment":{"python":sys.version,"mpmath":mpmath.__version__,"platform":platform.platform()},"interval_dps":iv.dps,"grid_per_quarter_axis":128,"theta":out(theta),"qmax_W_m3":out(qmax),"Fourier_sum_upper":out(sum_bound),"mean_zero_lift_sup_upper_K":out(B),"barrier_shift_K":out(delta),"field_enclosure_K":["77.83","78.31"],"mean_enclosure_K":["77.92","78.22"],"cases":[]}
for Ps in ['1715.0733788658429','1550']:
    P=v(Ps); Imax=2*P/(iv.pi*w*w)
    assert g*arL/(1+Imax/IsH)>b
    lo=envelope_integral(Tlo,P); hi=envelope_integral(Thi,P)
    assert lo.b<0 and hi.a>0,(Ps,lo,hi)
    demand=P*(1-(1-m)*beta**2*iv.exp(-hmax*ell))
    # uniform Lipschitz and dissipation for local servo theorem, fixed P reference
    Imin=Imax*iv.exp(-a*a/w**2-hmax*ell)
    htmin=200*pmin*Imin/((1+Imax/Is0)*(1+ph)**2)
    lamb=g*(1-theta)*htmin
    Cvmax=v('.3')*band_hi**3/(band_hi**3+100**3)/v('.005')**3
    decay=lamb/Cvmax
    # |source change| <= (g*amax+b) fmax |P-P*|, since h_I>0.
    lip=(g*amax+b)*2/(iv.pi*w*w)
    results['cases'].append(dict(P_W=Ps,reference_net_at_78_02_W=out(lo),reference_net_at_78_12_W=out(hi),uniform_pump_demand_upper_W=out(demand),thermal_lambda_W_m3_K=out(lamb),fixed_power_decay_per_s_lower=out(decay),source_Lipschitz_W_m3_per_W=out(lip),beta=out(beta)))
    print(Ps,'net',lo,hi,'demand bound',demand,flush=True)
assert v(results['cases'][1]['P_W'])==1550
assert v('1550')*(1-(1-m)*beta**2*iv.exp(-hmax*ell))<v('19.62')
# Uniform fixed-coupler servo: choose c=0.012 and |X|^2<=1550 at equilibrium;
# p_return lower gives required input <= P/c*(1-sqrt((1-c)(1-m))*beta*exp(-hmax ell/2))^2.
c=v('.012')
req=v('1550')/c*(1-iv.sqrt((1-c)*(1-m))*beta*iv.exp(-hmax*ell/2))**2
assert req < 20
phase=v('.001'); detuned=req+v(1550)/c*phase**2
assert detuned < 20
results['servo_detuning_rad']=out(phase);results['servo_detuned_input_upper_W']=out(detuned)
results['servo_coupling']=out(c);results['servo_equilibrium_input_upper_W']=out(req)
tight_h=200*p(v('78.31'))+b
results['continuum_1550_demand_upper_W']=out(v(1550)*(1-(1-m)*beta**2*iv.exp(-tight_h*ell)))
results['continuum_R03_demand_upper_W']=out(v('1715.0733788658429')*(1-(1-m)*beta**2*iv.exp(-tight_h*ell)))
# A simpler decimal conservative enclosure, T0 + v +/- delta; v mean zero.
# For mean, the pointwise barrier comparison gives |mean-T0|<=delta.
results['status']='PASS: weak continuum existence and uniqueness theorem hypotheses, analytic pointwise/mean enclosure; conservative pump feasibility at 1550 W circulation; no full vector geometry claim'
Path('r04_certificate.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
