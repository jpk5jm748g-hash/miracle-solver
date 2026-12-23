"""Exact rational maximum of a conservative spatial WPE guarantee, not a maximum of physical WPE."""
from fractions import Fraction as F
import json,itertools,sympy as S
from r3 import D
Q=lambda x:F(str(x));R=lambda x:S.Rational(x.numerator,x.denominator)
x=S.Symbol('s');ta=F(300);t=F(3588,10**9);areaR=t/160+F(5,2*10**8)

def solve(rows,f,cf):
 T=[F(r['T_K']) for r in rows];P=[Q(r['Pin_area_Wm2']) for r in rows];O=[Q(r['Pout_area_Wm2']) for r in rows];J=[Q(r['J_kAcm2']) for r in rows];G=[Q(r['darkgain_cm'])-Q(r['loss_cm']) for r in rows];H=[p-o for p,o in zip(P,O)]
 assert all(h>0 for h in H) and all(a>b for a,b in zip(H,H[1:])) and all(a>b for a,b in zip(J,J[1:])) and all(a>b for a,b in zip(G,G[1:])) and all(O[i]*P[i+1]>O[i+1]*P[i] for i in range(len(T)-1))
 assert min(G)>F(1,10)
 # sink lies in first cell 275--300. T <= U(s) from constant maximal source comparison.
 Hs=R(H[0])+R((H[1]-H[0])/(T[1]-T[0]))*(x-R(T[0]));Js=R(J[0])+R((J[1]-J[0])/(T[1]-T[0]))*(x-R(T[0]));U=x+R((1+f)*areaR)*Hs
 assert S.diff(U,x)>0
 jlimit=R(5/(1+f));lo=max(R(T[0]),S.solve(Js-jlimit,x)[0]);hi=min(R(ta),S.solve(U-R(T[-1]),x)[0]);base=dict(ns=rows[0]['ns_m2'],shape_exact=str(f),cop_exact=str(cf),sink_range_exact=[str(lo),str(hi)])
 if lo>hi:return dict(**base,feasible=False)
 candidates=[]
 for i in range(len(T)-1):
  a=max(lo,S.solve(U-R(T[i]),x)[0]);b=min(hi,S.solve(U-R(T[i+1]),x)[0]);
  if a>b:continue
  p=R(P[i])+R((P[i+1]-P[i])/(T[i+1]-T[i]))*(U-R(T[i]));o=R(O[i])+R((O[i+1]-O[i])/(T[i+1]-T[i]))*(U-R(T[i]));h=p-o
  num=S.expand(o*x);den=S.expand(p*x+h*(300-x)/R(cf));d=S.Poly(S.diff(num,x)*den-num*S.diff(den,x),x);roots=[] if d.is_zero else [r[0] for r in d.intervals(eps=S.Rational(1,10**12),inf=a,sup=b)]
  for l,u in [(a,a),(b,b)]+roots:
   l=max(l,a);u=min(u,b)
   if l>u:continue
   mid=(l+u)/2;bounds=lambda z:(min(z.subs(x,l),z.subs(x,u)),max(z.subs(x,l),z.subs(x,u)))
   pl,ph=bounds(p);ol,oh=bounds(o);hl,hh=bounds(h);low=ol/(ph+hh*(300/l-1)/R(cf));up=oh/(pl+hl*(300/u-1)/R(cf));v=(num/den).subs(x,mid);assert low<=v<=up
   candidates.append(dict(sink_exact=str(mid),upper_temperature_exact=str(U.subs(x,mid)),value_exact=str(v),lower_exact=str(low),upper_exact=str(up)))
 best=max(candidates,key=lambda v:S.Rational(v['value_exact']));lower=S.Rational(best['value_exact']);upper=max(S.Rational(v['upper_exact']) for v in candidates)
 return dict(**base,feasible=True,best=best,lower=float(lower),upper=float(upper),lower_exact=str(lower),upper_exact=str(upper),candidates=candidates)
if __name__=='__main__':
 raw=json.loads((D/'r6_midthermal.json').read_text());groups=[[v for v in raw if v['ns_m2']==ns and 275<=v['T_K']<=400] for ns in [8e14,9e14]];rows=[solve(g,f,c) for g,f,c in itertools.product(groups,[F(0),F(1,40),F(1,20),F(1,10),F(1,2)],[F(1),F(1,2),F(1,4)])];(D/'r9_robust.json').write_text(json.dumps(rows,indent=2));
 for r in rows:
  if r['cop_exact']=='1':print(r['ns'],r['shape_exact'],r['feasible'],r.get('lower'),float(S.Rational(r['best']['sink_exact'])) if r['feasible'] else None,float(S.Rational(r['best']['upper_temperature_exact'])) if r['feasible'] else None)
