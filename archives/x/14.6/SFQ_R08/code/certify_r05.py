"""Outward constants for path change of measure, guarded sampling, pointer and rated-plant scenario.
Statistical bound is conditional on ideal iid random words; no physical BER claim.
"""
import json,math
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
iv.dps=60; I=iv.mpf; ROOT=Path(__file__).resolve().parents[1]
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');h=I('.005');beta=I('.5');th=kb*T/(a*I('.0001'));sig=iv.sqrt(8*th)
Bcap=9*iv.sqrt(h); Fmax=I('.55')+I('2.3')+1+I('1.6')*I('8.5')+I('2.6')*I('3.5')*h
vinc=(4+Fmax)*h/beta+sig*Bcap;assert vinc.b<I('.5').a and (4*h).b<I('.5').a
err=I('2.6')*((4+Fmax)*h*h/(2*beta)+sig*Bcap*h)+I('.5')*I('3.5')**2*h*h
K=17*3*err**2/(2*th);bridge=4*3*3400*iv.exp(-I('40.5'));assert K.b<I('.093').a and bridge.b<I('1.052e-13').a
# Exact binary64 constants from integer ratios.
def exactfloat(x):
 n,d=float(x).as_integer_ratio();return I(n)/I(d)
E=iv.exp(-2*h);A=(1-E)/2;B=h-A;C=h*h/2-h/2+A/2;J=(1-E*E)/4
pp=8*th/4*(h-2*A+J);pv=8*th/2*(A-J);vv=8*th*J;sp=iv.sqrt(pp);cv=pv/sp;sv=iv.sqrt(vv-cv*cv)
for val,exact in zip([.9900498337491681,.0049750831254159735,2.491687458402679e-5,4.156270798660652e-8,2.414407998877271e-5,.007225149112084138,.004192330262073284],[E,A,B,C,sp,cv,sv]):
 assert (abs(exactfloat(val)-exact)/abs(exact)).b<I('1e-15').a
p0=iv.atan2(I('.55'),iv.sqrt(1-I('.55')**2));q=p0+2*iv.pi;bar=2*(iv.sqrt(1-I('.55')**2)-I('.55')*iv.atan2(iv.sqrt(1-I('.55')**2),I('.55')))
assert abs(exactfloat(.5823642378687435)-p0).b<I('1e-15').a
assert abs(exactfloat(6.865549545048330)-q).b<I('2e-15').a
assert abs(exactfloat(math.pi)-iv.pi).b<I('2e-16').a
assert abs(exactfloat(math.log(2))-iv.ln(2)).b<I('1e-16').a
# Verify stability constants and geometric accumulation under manuscript bounds.
assert (iv.sqrt(I(2)+I('2.2')**2/beta+1/beta**2)).b<4
assert (-1+iv.sqrt(3)).b<1
rem=(iv.sqrt(3)*iv.sqrt(I('2.2')**2+2)+iv.sqrt(beta+h*h/9)*iv.sqrt(16+I('2.2')**2/beta));assert rem.b<9
L=1+h+17*h*h;rad=L**3400*I('1e-14')+I('1e-12')*(L**3400-1)/(L-1);assert rad.b<I('.018').a
assert (I('8.48')+rad).b<I('8.5').a and (I('3.47')+rad/iv.sqrt(beta)).b<I('3.5').a
rterm=iv.sqrt(I('.49')+I('1e-12'))+rad+I('1e-13');assert (I('1.1')*rterm**2).b<bar.a
assert rterm.b<(iv.pi-2*p0).a
# Taylor and roundoff bounds (u=2^-53; details in proof).
u=I(2)**-53;gam=lambda n:n*u/(1-n*u)
assert (I('.786')**20/math.factorial(20)).b<I('1e-18').a
assert (2*(I('.334')**43)/(43*(1-I('.334')**2))).b<I('1e-20').a
assert (gam(100)*I(42)+I('3e-14')).b<I('6e-13').a
# Coarse per-coordinate evaluation bounds from roundoff budget table.
# F and G bounds (errors in sine/cos, laplacian and arithmetic).
Ferror=I('5e-14')+I('.4')*I('3e-14')+gam(12)*I(20)
Gerror=4*I('5e-14')+I('.4')*I('3e-14')+gam(12)*I(20)
assert Ferror.b<I('3e-13').a and Gerror.b<I('5e-13').a
pe=I('1e-15')*I(10)+B*Ferror+C*Gerror+sp*I('1e-11')+gam(12)*I(10)
ve=I('1e-15')*I(40)+2*B*Ferror+B*Gerror+(cv+sv)*I('1e-11')+gam(12)*I(6)
assert (iv.sqrt(3*pe**2+3*beta*ve**2)).b<I('1e-12').a
# Conservative Bernoulli upper: invert binomial tail at rational q0, no numerical quantile needed.
r=json.loads((ROOT/'data/r05_guarded_local.json').read_text());n=r['n'];k=r['union_flags'];assert (n,k)==(8192,1)
q0=I('.000811');cdf=sum(math.comb(n,j)*q0**j*(1-q0)**(n-j) for j in range(k+1));assert cdf.b<I('.01').a
qU=I('.000812');assert (q0+bridge).b<qU.a
pU=iv.exp(11*K/2)*qU**(I(11)/12);assert pU.b<I('.00245').a
qext=I('.000141');assert ((1-qext+bridge)**32768).b<I('.01').a
pExt=iv.exp(13*K/2)*qext**(I(13)/14);assert pExt.b<I('.000487').a
# Majority under uniform conditional upper bound, ideal voter only.
maj=[]
for N in range(1,12,2):
 M=N//2+1;val=I(math.comb(N,M))*I('.00245')**M;maj.append({'replicas':N,'upper':str(val)})
assert I(math.comb(11,6))*I('.00245')**6<I('1e-12')
# Quantum Gaussian pointer / classical conditional kick example.
HB=I('6.62607015e-34')/(2*iv.pi);Ic=I('.002');R=I('.025');tau=a/(Ic*R);EJ=a*Ic;Cmem=beta*a/(Ic*R**2);M=Cmem*a*a;eff=HB/(EJ*tau);sigma=I('.2');pk=eff/(2*sigma);kick=I('.01')*iv.sqrt(beta)
qtail=2*iv.exp(-kick**2/(2*pk**2));heat=HB**2/(8*M*sigma**2)
# Same constants as R04 idle theorem; replace final premeasurement radius by .29.
lo=I('.196');hi=I('.686');ell2=I('.42');c0=I('.03');theta=kb*T/EJ;rpre=I('.29');rpost=I('.3');RR=I('.55');x=I(['1.89549426703','1.89549426704']);h0=I('.002');extra=h0**2/(4*(I('.44')-ell2))
ret=[]
for t in [I(240),I('240.5')]:
 ret.append(iv.exp(-ell2*lo*rpre*rpre/theta+ell2*hi*RR*RR*iv.exp(-c0*t)/theta+(ell2/theta)*(theta/beta+extra)*(1-iv.exp(-c0*t))/c0))
read=iv.exp(-(x-rpre)**2/(2*sigma*sigma));total=I('5.087e-26')+I('7.196e-33')+max(z.b for z in ret)+read+qtail;assert total.b<I('1.517e-14').a
fdt=[]
for freq in ['10e9','100e9','241.8e9']:
 z=I('6.62607015e-34')*I(freq)/(2*kb*T);r=z*(iv.exp(2*z)+1)/(iv.exp(2*z)-1);assert r.b<(1+z*z/3).b;fdt.append({'frequency_Hz':freq,'ratio':str(r),'upper':str(1+z*z/3)})
# Rated point scenario: exact rational enumeration. No actual cooler load curve or PDK.
rows=[];plant=F(12500);warm=F(1);area=F(30);fmin=F(500);fmax=F(2000);budget=F(300000)
for fam,A0,e0,d,p,fl,fu in [('SFQ',F('.1024'),F(30),F('.1'),F(30),F(5),F(20)),('AQFP',F('.2048'),F('.2'),F('.275'),F(10),F('.5'),F(5))]:
 for n in range(1,int(area//A0)+1):
  Lf=max(fl,fmin/n);Uf=min(fu,fmax/n)
  if Lf>Uf:continue
  # Same 0.3 mW active chip budget as R02. Prove entire interval feasible, or skip to avoid incorrect root assumption.
  assert n*(p+e0*Uf+d*Uf*Uf)<=budget
  # E=fJ: 10 + .001(e0+d*f+p/f) + 1e6*(plant+warm)/(n*f).
  assert F('.001')*d*Uf*Uf < F('.001')*p+10**6*(plant+warm)/n
  f=Uf;cold=e0+d*f+p/f;energy=F(10)+cold/1000+10**6*(plant+warm)/(n*f)
  rows.append((energy,fam,n,f,cold,n*f,n*(p+e0*f+d*f*f),n*A0))
rows.sort();assert rows[0][0]<rows[1][0];best={}
for fam in ['SFQ','AQFP']:
 z=min(r for r in rows if r[1]==fam);best[fam]=dict(zip(['wall_fJ','family','lanes','GHz','cold_aJ','Gops','cold_nW','area_mm2'],[float(x) if not isinstance(x,str) else x for x in z]))
cap=I('5.731483213905311e-12');areaJJ=I('.00009803')/I('.0001');basecap=I('.5')*a/(I('.0001')*25)
out={'change_measure':{'theta':str(th),'velocity_increment_upper':str(vinc),'force_error_upper':str(err),'K':str(K),'bridge_upper':str(bridge),'grid_probability_bound':str(q0),'binomial_CDF_at_bound':str(cdf),'conditional_99percent_continuous_upper':str(pU),'unverified_external_ideal_grid_conditional_upper':str(pExt),'scope':'conditional statistical statement for iid uniform words, exact model initial state, terminal capture only'},'roundoff':{'stability_L':str(L),'final_radius':str(rad),'terminal_energy_upper':str(I('1.1')*rterm**2),'barrier':str(bar),'local_error_upper':str(iv.sqrt(3*pe**2+3*beta*ve**2))},'redundancy':maj,'pointer':{'effective_hbar':str(eff),'sigma_normalized_momentum':str(pk),'sigma_velocity':str(pk/beta),'kick_threshold':str(kick),'kick_probability_upper':str(qtail),'added_mean_energy_J':str(heat),'return_bound':str(max(z.b for z in ret)),'read_bound':str(read),'classical_conditional_total':str(total)},'fdt':fdt,'rated_plant':{'feasible':len(rows),'best':best,'ratio_W_per_W_rated_point':6250,'scope':'fixed nameplate power scenario and inherited hypothetical R02 lane model, no measured system efficiency'},'process':{'area_JJ_um2':str(areaJJ),'effective_capacitance_pF_um2':str(cap*I('1e12')/areaJJ),'relative_C_per_current_vs_R01':str((cap/I('.00009803'))/(basecap/I('.0001')))}}
(ROOT/'data/r05_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
