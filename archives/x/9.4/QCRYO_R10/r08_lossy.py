#!/usr/bin/env python3
"""Exact rational sufficient internal-filter-loss budget on the low stopband.
Component effective series/shunt loss caps are design requirements, not measured Q."""
from r08_channelizer import *
# import definitions only, not executing common receiver
s=(P/'r08_common.py').read_text().split('# spectral hazards')[0]; ns={'__file__':str(P/'r08_common.py')};exec(s,ns)
B=ns['B'];tol=ns['tol'];Qc=ns['Qc'];div=ns['div'];omega=ns['omega'];comp=ns['comp'];bounds_x=ns['bounds_x']
# use dimensionless prototype, absolute Rs/G caps, each branch identical budgets.
def segment(f,rs,gs):
 entries=[];w=omega(f)
 for row in rows:
  Cp=comp(row,'Cport_fF','1e-15');cc=comp(row,'Cqr_fF','1e-15');cg=comp(row,'Cground_pF','1e-12');L=comp(row,'Lr_nH','1e-9');wc=mul(w,Cp);gx=mul((g,g),bounds_x(f,F(row['fr_GHz'])));br=add(mul(w,add(add(cg,cc),Cp)),neg(div((F(1),F(1)),mul(w,L))));assert br[1]<0
  b=add(add(div(gx,(R,R)),wc),neg(div(sq(wc),br)));beta=div(mul(wc,mul(w,cc)),br);X=mul((R,R),gx)
  # D=1+zY, ReD=1+Rs G-X B. Avoid relying on ImD.
  realD=add(add((F(1),F(1)),(F(0),rs*gs)),neg(mul(X,b)));d=sq(realD)[0];assert d>0
  v=sq(beta)[1]/(Qc*tol[0]*d);entries.append((v,d,sq(b)[1]+gs*gs,sq(X)[1]+rs*rs))
 S=sum(v for v,d,y,z in entries);ext=R*S;series=sum(2*rs*(v+y*R*R*S/d) for v,d,y,z in entries);shunt=sum(2*gs*(z*v+R*R*S/d) for v,d,y,z in entries)
 return ext,series,shunt
out=[]
for rs,gs in [(F('.1'),F('1e-5')),(F('.1'),F('1e-6')),(F('.01'),F('1e-6')),(F('.01'),F('1e-7')),(F('.001'),F('1e-7'))]:
 lo=F('4.9');hi=F('5.1');maxv=F(0);parts=None
 while lo<hi:
  nxt=min(lo+F('.001'),hi);v=segment((lo,nxt),rs,gs)
  if sum(v)>maxv:maxv=sum(v);parts=v
  lo=nxt
 row=dict(series_R_ohm=float(rs),shunt_G_S=float(gs),total_upper_s_inv=float(maxv),external_at_worst=float(parts[0]),series_at_worst=float(parts[1]),shunt_at_worst=float(parts[2]),remaining_after_control_and_filter_s_inv=100-2*np.pi*10-float(maxv));out.append(row);print(row,flush=True)
(P/'r08_lossy.json').write_text(json.dumps(dict(rows=out,scope='Rational interval low-band aggregate dissipation bound, ideal remaining elements, independently stipulated Rs/G caps; no high-frequency driven bath or measured Q.'),indent=2))
