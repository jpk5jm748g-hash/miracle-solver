#!/usr/bin/env python3
"""Interval STO Temple bound with explicit positive electron-repulsion correction.
No high-precision lower claim. Outward mpmath arithmetic, analytic quadrature bounds.
"""
from mpmath import iv
from pathlib import Path
import json
iv.dps=35; I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'

def calc(R):
 a=I('1.2'); x=a*R; d=I('.002'); n=6000
 prim=lambda t:(t/2+I('.25'))*iv.exp(-2*t)
 Jmid=I(0)
 for k in range(n):
  s=(I(k)+I('.5'))*d
  Jmid+=2*(prim(abs(s-x))-prim(s+x))/(s*x)*d
 # positive integral: lower not needed for upper variance
 J2hi=a*a*(iv.exp(d)*Jmid+2*iv.exp(-2*(n*d-x)))
 S=iv.exp(-x)*(1+x+x*x/3);J=1/R-iv.exp(-2*x)*(a+1/R);K=a*iv.exp(-x)*(1+x);K2=2*a*a*iv.exp(-x);C=a/R*(1-iv.exp(-2*x))
 # KAA positive decreasing t integrand; right rectangle, drop t>12
 KAA=I(0)
 for k in range(1,n+1):
  t=I(k)*d;u=R+t
  KAA+=iv.exp(-a*u)*(2*u*iv.log(1+2*R/t)-2*R)*d
 KAA*=a**3/R
 m=((a-1)*a-J+(a-2)*K)/(1+S);mu=-a*a/2+m
 vhi=((a-1)**2*2*a*a+J2hi-2*(a-1)*C+((a-1)**2+1)*K2-2*(a-1)*KAA)/(1+S)-m*m
 assert mu.b<I('-.5')
 L=mu-vhi/(-I('.5')-mu); L=I(L.a)
 S2=iv.exp(-2*R)*(1+2*R+4*R**2/3);O=-I('.5')-I('.75')*(1-S2); O=I(O.a)
 assert L.b<O.a and mu.b<O.a
 gap=O-L;f=(-I('.5')-mu)/(-I('.5')-L);f=I(f.a);assert f.a>0 and f.b<1
 base=2*L+1/R;best=None
 for k in range(25,81):
  b=I(k)/10;d0=b-R/2
  tail=2/(1+S)*iv.exp(-2*a*d0)*(1+2*a*d0+2*a*a*d0*d0)
  if tail.b>=1:continue
  p=(1-tail)**2; p=I(p.a); F=f*f
  if (F+p).a<=1:continue
  q=(iv.sqrt(F*p)-iv.sqrt((1-F)*(1-p)))**2;q=I(q.a)
  v=1/(2*b);shift=2*gap*v*q/(gap+v+iv.sqrt((gap+v)**2-4*gap*v*q))
  lower=base+shift
  if best is None or lower.a>best[0].a:best=(lower,b,q,shift)
 assert best is not None
 lower,b,q,shift=best
 return {k:str(v) for k,v in dict(R=R,mu=mu,variance_upper=vhi,one_electron_lower=L,odd_lower=O,one_electron_overlap_floor=f,uncorrected_H2_lower=base,localization_radius=b,pair_localization_floor=q,repulsion_shift=shift,improved_H2_lower=lower,odd_H2_lower=L+O+1/R,essential_threshold_lower=L+1/R).items()},lower,L
if __name__=='__main__':
 rows=[]
 for r in [I('1.4011'),I('1.35'),I('1.45')]:
  row,lower,L=calc(r);rows.append(row);print(json.dumps(row,indent=2),flush=True)
  if r==I('1.4011'):
   assert lower.a>I('-1.83310');assert (L+1/r).a>I('-.60')
 (D/'v5_spectral.json').write_text(json.dumps(rows,indent=2))
