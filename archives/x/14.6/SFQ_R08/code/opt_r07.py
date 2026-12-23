"""Exact interval certification of two thresholds in a finite-policy continuous scaling class.
The threshold is for the sufficient bound, not the true physical BER.
"""
from pathlib import Path
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import json, math
from mpmath import iv, mp
root=Path(__file__).resolve().parents[1]; z=json.loads((root/'data/r07_component_certificate.json').read_text()); iv.dps=50;mp.dps=40; I=iv.mpf
D=Decimal
def ends(st):return [D(t.strip()) for t in st.strip('[]').split(',')]
def round_bound(st,up):
 v=ends(st)[int(up)]; return str(v.quantize(D('0.000000000001'),rounding=ROUND_CEILING if up else ROUND_FLOOR))
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');M=I(40);ratio=I('1.5')
params=[];coef=[];coefmp=[]
for r in z['window_bounds']:
 A=round_bound(r['Amax_upper'],True);B=round_bound(r['B_upper'],True);rr=round_bound(r['radius_lower'],False)
 params.append({'Aplus':A,'Bplus':B,'rminus':rr})
 one=[];one_mp=[]
 for j in range(1,51):
  s=I(j)/50;sc=1+s*I(B)/ratio
  lp=s*iv.ln(M)+I('1.5')*iv.ln(sc); slope=s*I(rr)**2*iv.exp(-I(A))*a/(ratio*8*kb*T*sc)
  one.append((lp,slope));one_mp.append((mp.mpf(float(lp.mid)),mp.mpf(float(slope.mid))))
 coef.append(one);coefmp.append(one_mp)
read=I('1.182e-26')
def P(Ic):
 return sum((I([min([I(1).a]+[iv.exp(lp-Ic*s).a for lp,s in c]),min([I(1).b]+[iv.exp(lp-Ic*s).b for lp,s in c])]) for c in coef),I(0))+read
def pfloat(Ic):
 return sum(min(1.,min(math.exp(min(0.,float(l)-Ic*float(s))) for l,s in c)) for c in coefmp)+float(read.mid)
thresholds={}
for name,target in [('one_module',I('1e-12')),('1637_modules_10pct_budget',I('1e-13')/1637)]:
 lo=.001;hi=.0017886
 for _ in range(40):
  mid=(lo+hi)/2
  if pfloat(mid)>float(target.mid):lo=mid
  else:hi=mid
 # outward decimal microamp bracket (1 nA resolution)
 l=math.floor(lo*1e9)-1;h=math.ceil(hi*1e9)+1; IL=I(l)/10**9;IH=I(h)/10**9
 pl=P(IL);ph=P(IH);assert pl.a>target.b and ph.b<target.a
 thresholds[name]={'target':str(target),'Ic_lower_A':str(IL),'Ic_upper_A':str(IH),'P_at_lower':str(pl),'P_at_upper':str(ph)}
 print(name,thresholds[name],flush=True)
# Moment invariant across entire interval [1mA, 1.7886mA], since the shift term grows with Ic.
K=I('1.237628'); Aend=I('-9.163509599169');res=I('0.000000069519');den=1-I('1.01')*K/ratio;frac=I('1.01')*iv.exp(Aend)/den
Imax=a/(I('1.84')*I('1e-13'));gmin=8*kb*T/(a*Imax.b);wmin=ratio*gmin
ret=iv.exp(101*res**2/wmin-I('1.5')*iv.ln(den)+frac*iv.ln(M));assert ret.b<M.a and frac.b<1
Vnorm=I('22.467');Vcmax=I('.002')/Vnorm; H=I(20); C=lambda Ic,Vc:I('.5')*a*Ic/Vc**2
Icopt=I(thresholds['1637_modules_10pct_budget']['Ic_upper_A'].strip('[]').split(',')[1].strip());assert Icopt.b<Imax.a
# Full-clock with no stalls, assumed one operation per lane per period; not physical mapping.
rate=Vcmax/(H*a);need=int(math.ceil(5e11/float(rate.a)));assert I(need)*rate.a>I('5e11') and I(need-1)*rate.b<I('5e11')
heat_per_I=I('130.389786387e-18')/I('.0017')
heat=heat_per_I*Icopt;Cap=C(Icopt,Vcmax);totalcap=I(need)*1637*3*Cap
# Assumed module count and area only, no claim that this is actual processor layout.
capdensity=totalcap/I('30e6') # F per um^2
wire=I('4.859e-17')*1637;assert wire.b<I('1e-13').a
out={'scope':'Sufficient certificate scaling frontier with fixed window policy grid and conservative rounded constants. The hypothetical count is not a mapped processor.','rounded_window_constants':params,'thresholds':thresholds,'moment_max_on_class':str(ret),'max_Ic_from_Lmin_A':str(Imax),'Vnorm_upper':str(Vnorm),'Vc_max_V':str(Vcmax),'wire_only_1637_first_failure_upper_at_1p7mA':str(wire),'selected_10pct_budget_upper_endpoint':{'Ic_A':str(Icopt),'Vc_V':str(Vcmax),'f_Hz':str(rate),'C_per_node_F':str(Cap),'L_H':str(a/(I('1.84')*Icopt)),'R_total_ohm':str(Vcmax/Icopt),'nominal_heat_upper_J':str(heat),'input_peak_A':str(I('38.234')*Icopt),'ideal_Carnot_heat_J':str(heat*300/T),'lanes_for_500Gop_s':need,'hypothetical_1637_modules_per_lane_total_capacitance_F':str(totalcap),'required_cap_density_F_per_um2_at_30mm2':str(capdensity)}}
(root/'data/r07_scaling_frontier.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['selected_10pct_budget_upper_endpoint'],indent=2));print('PASS: continuous scaling-class threshold brackets')
