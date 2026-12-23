"""Exact rational robust error-box certificate for archived mid-IR affine nodes.
Errors are prescribed engineering budgets, NOT measured or certified model-form errors.
"""
import json
from fractions import Fraction as F
import sympy as S
from r3 import D
Q=lambda v:F(str(v))
R=lambda v:S.Rational(v.numerator,v.denominator)
x=S.Symbol('s')
rlo,rhi=F(2,10**8),F(5,10**8)

def row(r):
 return tuple(Q(r[k]) for k in ['T_K','Pin_area_Wm2','Pout_area_Wm2','J_kAcm2','darkgain_cm','loss_cm'])
def lin(a,b,t):return tuple(u+(v-u)*(t-a[0])/(b[0]-a[0]) for u,v in zip(a,b))
def margins(a,d):return (5-(1+d)*a[3],(1-d)*a[4]-(1+d)*a[5]-F(1,10))

def clip(rows,d):
 good=[row(r) for r in rows if r['stim_ps']>0 and r['J_kAcm2']<=5 and r['poisson_defect_V']<2e-8 and r['match_min']>.95]
 out=[]
 for a,b in zip(good,good[1:]):
  lo,hi=a[0],b[0]
  for ma,mb in zip(margins(a,d),margins(b,d)):
   if ma<0 and mb<0:lo,hi=1,0;break
   if ma<0:lo=max(lo,a[0]+(b[0]-a[0])*(-ma)/(mb-ma))
   if mb<0:hi=min(hi,a[0]+(b[0]-a[0])*ma/(ma-mb))
  if lo<hi:
   p,q=lin(a,b,lo),lin(a,b,hi)
   if out:assert out[-1]==p, 'noncontiguous feasible component'
   else:out.append(p)
   out.append(q)
 return out

def solve(rows,d,c):
 base=dict(ns=rows[0]['ns_m2'],error_exact=str(d),cop_exact=str(c))
 ts=clip(rows,d)
 if len(ts)<2:return dict(**base,feasible=False,reason='no qualified temperature interval')
 T=[a[0] for a in ts];p=[a[1]*(1+d) for a in ts];o=[a[2]*(1-d) for a in ts];h=[a-b for a,b in zip(p,o)];hmin=[a[1]*(1-d)-a[2]*(1+d) for a in ts]
 assert all(v>0 for v in hmin) and all(v>0 for v in o)
 assert all(b/a>v/u for a,b,u,v in zip(p,o,p[1:],o[1:]))
 knots=[t-rhi*q for t,q in zip(T,h)];assert all(b>a for a,b in zip(knots,knots[1:]))
 low_knots=[t-rhi*q for t,q in zip(T,hmin)];assert all(b>a for a,b in zip(low_knots,low_knots[1:]))
 slo=max(F(250),T[0]-rlo*hmin[0]);shi=min(F(300),T[-1]-rhi*h[-1]);base.update(T_interval_exact=[str(T[0]),str(T[-1])],sink_interval_exact=[str(slo),str(shi)])
 if slo>shi:return dict(**base,feasible=False,reason='no common sink interval')
 cand=[]
 for i in range(len(ts)-1):
  a,b=max(slo,knots[i]),min(shi,knots[i+1]);
  if a>b:continue
  def line(vals):return R(vals[i])+R((vals[i+1]-vals[i])/(knots[i+1]-knots[i]))*(x-R(knots[i]))
  P,O,H=line(p),line(o),line(h);den=S.expand(P*x+H*(300-x)/R(c));num=S.expand(O*x);der=S.Poly(S.diff(num,x)*den-num*S.diff(den,x),x)
  roots=[] if der.is_zero else der.intervals(eps=S.Rational(1,10**12),inf=R(a),sup=R(b))
  for l,u in [(R(a),R(a)),(R(b),R(b))]+[v[0] for v in roots]:
   l=max(l,R(a));u=min(u,R(b));
   if l>u:continue
   bounds=lambda z:(min(z.subs(x,l),z.subs(x,u)),max(z.subs(x,l),z.subs(x,u)))
   ol,oh=bounds(O);pl,ph=bounds(P);hl,hh=bounds(H);low=ol/(ph+hh*(300/l-1)/R(c));up=oh/(pl+hl*(300/u-1)/R(c));mid=(l+u)/2;val=(num/den).subs(x,mid);assert low<=val<=up
   temp=R(T[i])+(mid-R(knots[i]))*R((T[i+1]-T[i])/(knots[i+1]-knots[i]))
   cand.append(dict(sink_exact=str(mid),sink_interval_exact=[str(l),str(u)],T_worst_exact=str(temp),value_exact=str(val),lower_exact=str(low),upper_exact=str(up)))
 best=max(cand,key=lambda q:S.Rational(q['value_exact']));lo=S.Rational(best['value_exact']);hi=max(S.Rational(q['upper_exact']) for q in cand)
 return dict(**base,feasible=True,lower=float(lo),upper=float(hi),lower_exact=str(lo),upper_exact=str(hi),best=best,candidates=cand)

if __name__=='__main__':
 raw=json.loads((D/'r6_midthermal.json').read_text());groups=[[r for r in raw if r['ns_m2']==n] for n in sorted(set(r['ns_m2'] for r in raw))]
 out=[solve(g,d,c) for g in groups for d in [F(0),F(1,100),F(1,40),F(1,20),F(1,10),F(3,20)] for c in [F(1),F(1,2),F(1,4)]]
 (D/'r8_robust.json').write_text(json.dumps(out,indent=2))
 for r in out:
  if r['cop_exact']=='1':print(r['ns'],r['error_exact'],r['feasible'],r.get('lower'),r.get('best',{}).get('sink_exact'),r.get('T_interval_exact'),r.get('sink_interval_exact'))
