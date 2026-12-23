#!/usr/bin/env python3
"""V10 exact rational nonlinear oscillator tails and constructive surface ambiguity.
All calculations are internal elementary arithmetic, not external solver results.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
ROOT=Path(__file__).resolve().parent
# Energy steps (n+1)*E0; E0=kB*1200 K ln2. T_h=400 K, T_c=300 K.
# Equal reservoir coupling gamma; a_n=(n+1)*(nh+nc), b_{n+1}=(n+1)*(2+nh+nc).
N=20
nh=lambda n:F(1,2**(3*(n+1))-1)
nc=lambda n:F(1,2**(4*(n+1))-1)
r=lambda n:(nh(n)+nc(n))/(2+nh(n)+nc(n))
p=[F(1)]
for n in range(N):p.append(p[-1]*r(n))
ZL=sum(p); ztail=p[-1]*r(N)/(1-r(N)); ZU=ZL+ztail
# stationary hot edge current = gamma (n+1) (nh-nc)/(2+nh+nc) times p_n, times E0(n+1).
# upper tail: coefficient <= (n+1)^2/2 (since (nh-nc)/(2+nh+nc)<1/2).
# sum_{j>=0}(M+j)^2 t^j = M^2/(1-t)+2 M t/(1-t)^2+t(1+t)/(1-t)^3.
t=r(N);M=N+1
jL=sum(p[n]*(n+1)**2*(nh(n)-nc(n))/(2+nh(n)+nc(n)) for n in range(N))
jtail=p[-1]/2*(F(M*M)/(1-t)+2*M*t/(1-t)**2+t*(1+t)/(1-t)**3)
jbounds=(jL/ZU,(jL+jtail)/ZL)
assert F(3352415,10**8)<jbounds[0]<=jbounds[1]<F(3352416,10**8)
assert jbounds[1]-jbounds[0]<F(105,10**195)
assert ztail/ZL<F(257,10**217)
# spectral support of surface state: bulk on-site 3, hopping 1, termination delta=2 (exact normalized units).
# E_s = 3+delta+1/delta; amplitude ratio -1/delta if hopping -1.
# fixed bulk spectrum [1,5]; surface state at 5.5, residue .75.
D=F(2); onsite=F(3); b=F(1); pole=onsite+D+b*b/D; residue=1-b*b/(D*D)
assert pole>onsite+2*b and residue>0
kB=1.380649e-23;E0=kB*1200*math.log(2); gamma=1e12
out={'scope':'Unbounded nonlinear Davies birth-death oscillator (not autonomous interacting field NESS); exact semi-infinite scalar surface counterexample.', 'oscillator':{'N':N,'p0_interval':[float(1/ZU),float(1/ZL)],'population_tail_upper':float(ztail/ZL),'current_normalized_interval':[float(x) for x in jbounds],'normalized_current_enclosure_decimal':['0.033','0.034'],'current_interval_W':[float(x)*E0*gamma for x in jbounds],'current_tail_unnormalized_upper':float(jtail),'entropy_production_W_per_K':float(jbounds[0])*E0*gamma*(1/300-1/400),'E0_eV':E0/1.602176634e-19,'gamma_per_s':gamma},'surface_example':{'bulk_band_squared_frequency':[1,5],'termination_shift':2,'surface_pole_squared_frequency':float(pole),'surface_spectral_weight':float(residue)}}
# Write rational exact certificate separately, decimal summary is only illustrative.
for k,v in [('current_lower',jbounds[0]),('current_upper',jbounds[1]),('Z_lower',ZL),('Z_upper',ZU),('current_tail_upper',jtail),('population_tail_upper',ztail/ZL)]:out['oscillator'][k+'_exact']=str(v)
# Avoid unverified preselected decimal bracket.
del out['oscillator']['normalized_current_enclosure_decimal']
(ROOT/'v10_math_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:{a:b for a,b in v.items() if not a.endswith('_exact')} if isinstance(v,dict) else v for k,v in out.items()},indent=2))
