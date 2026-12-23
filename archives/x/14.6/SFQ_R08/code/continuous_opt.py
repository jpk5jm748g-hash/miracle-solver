"""Analytic continuous-clock optimization with outward interval comparison.
Units: GHz, aJ, nW, mm^2, fJ. All input coefficients hypothetical.
No measured cell library, BER or technology qualification is implied.
"""
from pathlib import Path
from mpmath import iv
from fractions import Fraction as F
import json,csv
iv.dps=45; I=iv.mpf; ROOT=Path(__file__).resolve().parents[1]
# P0 includes static cryogenic overhead and its refrigeration, counted once.
area=F(30); throughput=F(500); io_cap=F(2000); Qavail=F(300000); P0_W=F(1); mult=F('1.001'); io_fJ=F(10)
# (name, area/lane, cold event baseline aJ, slope aJ/GHz, static nW/lane, min and max GHz)
families=[('SFQ',F('.1024'),F(30),F('.1'),F(30),F(5),F(20)),('AQFP',F('.2048'),F('.2'),F('.275'),F(10),F('.5'),F(5))]
def ivf(f):return I(f.numerator)/f.denominator
def mid(x):return float(x.mid)
def lohi(x):return str(x)
def maxiv(a,b):return I([max(a.a,b.a),max(a.b,b.b)])
def miniv(a,b):return I([min(a.a,b.a),min(a.b,b.b)])
rows=[]; totals={}; rejected={}; candidates=[]
for name,A,e0,d,p,fl,fu in families:
 count=0; rejects=0; ns=int(area//A)
 for n in range(1,ns+1):
  low=max(fl,throughput/n); upper=min(fu,io_cap/n)
  # Test cooling inequality at the exact lower clock, then root of increasing quadratic.
  if low>upper or n*(p+e0*low+d*low*low)>Qavail: rejects+=1;continue
  L=ivf(low); U=ivf(upper); rem=Qavail/n-p
  assert rem>0
  a,b,c=map(ivf,(d,e0,rem)); cool=2*c/(b+iv.sqrt(b*b+4*a*c))
  U=miniv(U,cool)
  # analytic minimizer of A f + B/f, clipped to the closed feasible interval
  B=mult*p+F(10**6)*P0_W/n; Acoef=mult*d
  f0=iv.sqrt(ivf(B/Acoef)); f=maxiv(L,miniv(U,f0))
  E=ivf(io_fJ+mult*e0)+ivf(Acoef)*f+ivf(B)/f
  cold=ivf(e0)+ivf(d)*f+ivf(p)/f; P=n*f*cold; rate=n*f
  rec={'family':name,'lanes':n,'clock_GHz':mid(f),'rate_Gops':mid(rate),'wall_fJ':mid(E),'cold_aJ':mid(cold),'active_cold_nW':mid(P),'area_mm2':float(n*A),'energy_interval':str(E),'clock_interval':str(f),'f_low':str(L),'f_high':str(U)}
  rows.append(rec); candidates.append((name,n,E,rec)); count+=1
 totals[name]=count;rejected[name]=rejects
assert len(candidates)>0
best=min(candidates,key=lambda z:mid(z[2])); assert all(best[2].b<z[2].a for z in candidates if z[:2]!=best[:2]); family_best={}
for name,*_ in families:
 group=[z for z in candidates if z[0]==name]; a=min(group,key=lambda z:mid(z[2])); assert all(a[2].b<z[2].a for z in group if z[:2]!=a[:2]); family_best[name]=a[3]
with (ROOT/'data/continuous_opt.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
res={'scope':'Analytically minimized continuous frequency at every feasible integer lane count; exact rational inputs, interval evaluation, unique global optimum of this specified hypothetical model only. No physical feasibility or BER qualification.','inputs':{'area_mm2':str(area),'required_rate_Gops':str(throughput),'io_cap_Gops':str(io_cap),'active_cold_budget_nW':str(Qavail),'P0_W':str(P0_W),'wall_multiplier_fJ_per_aJ':str(mult),'warm_io_fJ':str(io_fJ),'families':[[str(x) for x in r] for r in families]},'feasible_counts':totals,'rejected_counts':rejected,'family_best':family_best,'global_best':best[3],'interval_separation_lower_fJ':str(min((z[2]-best[2]).a for z in candidates if z[:2]!=best[:2]))}
(ROOT/'data/continuous_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
