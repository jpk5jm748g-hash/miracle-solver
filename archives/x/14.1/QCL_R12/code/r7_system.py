"""Exact system-efficiency certificate on R6 piecewise-affine surrogate.
Temperature-resistance feasibility inherited and checked from all qualified nodes.
Polynomial stationary root isolation and rational interval evaluation."""
import json
from fractions import Fraction as F
import sympy as S
from r3 import D
Q=lambda v:F(str(v))
R=lambda v:S.Rational(v.numerator,v.denominator)
x=S.Symbol('s')
def solve(rows,c):
 good=sorted([r for r in rows if r['stim_ps']>0 and r['J_kAcm2']<=5 and r['poisson_defect_V']<2e-8 and r['match_min']>.95],key=lambda r:r['T_K'])
 ts=[Q(r['T_K']) for r in good];pi=[Q(r['Pin_area_Wm2']) for r in good];po=[Q(r['Pout_area_Wm2']) for r in good];H=[a-b for a,b in zip(pi,po)];eta=[o/p for o,p in zip(po,pi)];assert all(b-a==25 for a,b in zip(ts,ts[1:])) and all(b<a for a,b in zip(eta,eta[1:])) and all(h>0 for h in H)
 rlo,rhi=F(2,10**8),F(5,10**8);assert all(1-rhi*(b-a)/(t2-t1)>0 for a,b,t1,t2 in zip(H,H[1:],ts,ts[1:]));slo=max(F(250),ts[0]-rlo*H[0]);shi=min(F(300),ts[-1]-rhi*H[-1]);assert slo<=shi
 # At fixed sink, system eta increases strictly in chip eta. Worst r = rhi.
 knots=[t-rhi*h for t,h in zip(ts,H)];cand=[]
 for i in range(len(ts)-1):
  a,b=max(slo,knots[i]),min(shi,knots[i+1]);
  if a>b:continue
  def linear(vals):
   m=(vals[i+1]-vals[i])/(knots[i+1]-knots[i]);return R(vals[i])+R(m)*(x-R(knots[i]))
  P,O,heat=linear(pi),linear(po),linear(H);den=S.expand(P*x+heat*(300-x)/R(c));num=S.expand(O*x);der=S.Poly(S.expand(S.diff(num,x)*den-num*S.diff(den,x)),x)
  roots=[] if der.is_zero else der.intervals(eps=S.Rational(1,10**12),inf=R(a),sup=R(b))
  for l,u in [(R(a),R(a)),(R(b),R(b))]+[v[0] for v in roots]:
   # positive interval product; O and P and H are affine; COP penalty positive and monotone.
   l=max(l,R(a));u=min(u,R(b));
   if l>u:continue
   bounds=lambda z:(min(z.subs(x,l),z.subs(x,u)),max(z.subs(x,l),z.subs(x,u)))
   ol,oh=bounds(O);pl,ph=bounds(P);hl,hh=bounds(heat)
   lower=ol/(ph+hh*(300/l-1)/R(c));upper=oh/(pl+hl*(300/u-1)/R(c));mid=(l+u)/2;val=(num/den).subs(x,mid);assert lower<=val<=upper
   cand.append(dict(sink_interval_exact=[str(l),str(u)],eta_lower_exact=str(lower),eta_upper_exact=str(upper),eta_mid_exact=str(val)))
 best=max(cand,key=lambda q:S.Rational(q['eta_mid_exact']));lower=S.Rational(best['eta_mid_exact']);upper=max(S.Rational(q['eta_upper_exact']) for q in cand);assert upper>=lower
 return dict(ns=rows[0]['ns_m2'],COP_fraction=str(c),sink_range=[float(slo),float(shi)],best_sink_interval=best['sink_interval_exact'],lower_exact=str(lower),upper_exact=str(upper),lower=float(lower),upper=float(upper),candidates=cand)
if __name__=='__main__':
 rows=json.loads((D/'r6_midthermal.json').read_text());out=[solve([r for r in rows if r['ns_m2']==ns],c) for ns in sorted(set(r['ns_m2'] for r in rows)) for c in [F(1),F(1,2),F(1,4)]];(D/'r7_system.json').write_text(json.dumps(out,indent=2));print([(r['ns'],r['COP_fraction'],r['best_sink_interval'],r['lower'],r['upper']) for r in out])
