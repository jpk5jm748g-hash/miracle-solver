"""Exact affine drive enclosure, sheet contact crowding, and pulse schedule.
All archived decimal response coefficients are treated as rationals; no continuum
or calibrated material-gain inference. Pure Python fractions + SymPy algebra.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,math,sympy as S
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'fabrication'
R=lambda x:S.Rational(str(x));I=S.I

def exact_box(K,fac,box):
 W=(K-K.H)/(2*I); W=S.re(W); A=W[1:,1:];assert A[0,0]<0 and A.det()>0
 # a=(1,(x+y)/2,x-y); use rational real x,y.
 x,y=S.symbols('x y',real=True);v=S.Matrix([1,(x+y)/2,x-y]);g=S.expand(fac*(v.T*W*v)[0]);grad=[S.diff(g,k) for k in (x,y)]
 lo,hi,lj,hj=box;pts=set((a,b) for a in (lo,hi) for b in (lj,hj))
 for a in (lo,hi):
  b=S.solve(grad[1].subs(x,a),y)[0]
  if lj<=b<=hj:pts.add((a,b))
 for b in (lj,hj):
  a=S.solve(grad[0].subs(y,b),x)[0]
  if lo<=a<=hi:pts.add((a,b))
 p=S.solve(grad,[x,y]);a,b=p[x],p[y]
 if lo<=a<=hi and lj<=b<=hj:pts.add((a,b))
 vv=[(g.subs({x:a,y:b}),a,b) for a,b in pts];low=min(vv);high=max(vv)
 return dict(box=list(map(str,box)),lower_exact=str(low[0]),upper_exact=str(high[0]),lower=float(low[0]),upper=float(high[0]),maximizer=[str(high[1]),str(high[2])],candidate_count=len(vv))
rows=[]
for div in (32,64):
 d=json.loads((D/f'r10_fullport_{div}.json').read_text());K=S.Matrix([[R(z[0])+I*R(z[1]) for z in rr] for rr in d['K']]);fac=R(d['fac']);W=(K-K.H)/(2*I);vals=[]
 for reverse in (False,True):
  p,q=map(R,(-.5,1.5) if not reverse else (1.5,-.5));v=S.Matrix([1,(p+q)/2,p-q]);work=S.simplify(fac*(v.H*W*v)[0]);z=K*v
  pw=[S.simplify(fac*S.im(S.conjugate(v[i])*z[i])) for i in range(3)];assert S.simplify(sum(pw)-work)==0
  for dx in map(R,[0,.025,.05,.1,.2]):
   if dx==0: cert=dict(box=list(map(str,(p,p,q,q))),lower_exact=str(work),upper_exact=str(work),lower=float(work),upper=float(work),maximizer=[str(p),str(q)],candidate_count=1)
   else:cert=exact_box(K,fac,(p-dx,p+dx,q-dx,q+dx))
   vals.append(dict(reverse=reverse,tolerance_period=float(dx),**cert))
  print('plane',d['grid'],reverse,float(work),'optical and electrical work',list(map(float,pw)))
 # exact conditional exclusion if the same normalized power form were a common physical map
 rows.append(dict(grid=d['grid'],cases=vals,scope='real prescribed affine lead planes in archived projected K, not passive closure or physical material gain'))
# sheet crowding: center-feed, uniform linear vertical g, insulating ends.
# x coth x <= 1 + x*x/3; x=(full length/2)*sqrt(Rsheet*g).
# For crowding <=1.25 require Rsheet*g <=3/L^2. Use full nominal ridge length as upper bound.
design=json.loads((F/'r11_design.json').read_text());base=json.loads((F/'design.json').read_text());geometry=[]
for g in design['review_cells']:
 mid='MIDIR' in g['cell'];tag='midIR' if mid else 'thz';cfg=base[tag];L=Q(str(g['length_um']))*Q('1e-6');w=Q(str(g['width_um']))*Q('1e-6');area=w*L;bound=Q(3)/L**2
 V=Q(str(cfg['drive_compliance_V']));Ic=Q(g['current_guard_exact']);tau=Q('1e-7');energy=Ic*V*tau
 # 2.5% each of nominal terminal pulse energy budget reserved for capacitive and inductive storage;
 # actual local deposition is not bounded by this ledger and must be checked.
 C=Q('.05')*energy/V**2;ind=Q('.05')*energy/Ic**2
 # example linearized g=1e8 S/m2; not a measured differential conductance.
 gg=Q('1e8');Rmax=bound/gg;x=float(L/2)*math.sqrt(float(gg*Q('.1')));crowding=x/math.tanh(x)
 geometry.append(dict(cell=g['cell'],Rsheet_g_upper_m_minus2=float(bound),Rsheet_g_upper_exact=str(bound),example_g_S_m2=float(gg),Rsheet_upper_ohm_per_sq=float(Rmax),example_Rsheet_0p1_crowding=crowding,current_guard_A=float(Ic),compliance_V=float(V),pulse_energy_J=float(energy),pulse_energy_exact=str(energy),C_budget_F=float(C),L_budget_H=float(ind),C_budget_exact=str(C),L_budget_exact=str(ind)))
 assert C*V**2/2+ind*Ic**2/2==energy/20
 print('sheet',g['cell'],float(bound),float(Rmax),'C pF',float(C)*1e12,'L nH',float(ind)*1e9)
# Current-limited duty envelope at 100 ns and a selected max duty of 0.01% or 1%.
# For each uncertainty case exact rational maximum normalized I*d under thermal comparison.
therm=json.loads((D/'r11_design.json').read_text())['thermal'];sched=[]
for geom,g in zip(geometry,design['review_cells']):
 mid='MIDIR' in geom['cell'];ts=Q(275 if mid else 77);lim=Q(400 if mid else 150);dt=lim-ts;Iguard=Q(g['current_guard_exact']);tau=Q('1e-7');
 for r in therm:
  if r['tag']!=('midIR' if mid else 'THz'):continue
  U=Q(r['U_exact']);peak=Q(r['peak_exact']);M_tau=peak-ts-U*tau/Q('.001');assert M_tau>0
  for duty in [Q('.0001'),Q('.001'),Q('.01')]:
   # x=I/Iguard scales the assumed local power bound exactly with current under fixed crowding factor.
   # d*min(1,dt/(M*tau+U*d)) is increasing (M*tau>0). Optimum at duty cap.
   frac=min(Q(1),dt/(M_tau+U*duty));avg=Iguard*frac*duty
   sched.append(dict(cell=geom['cell'],relative_material_box=r['relative_material_box'],duty_cap=float(duty),max_current_fraction=float(frac),peak_current_A=float(Iguard*frac),max_average_current_A=float(avg),max_average_current_exact=str(avg),scope='maximum of declared thermal comparison screen, not laser output or actual safe current'))
   assert frac*(M_tau+U*duty)<=dt
out=dict(affine=rows,geometry=geometry,schedule=sched,scope='finite matrix exact prescribed affine plane test; linear sheet contact sufficient condition; terminal energy budget and exact comparison-screen current/duty optimization. No real laser threshold or process certification.')
(D/'r12_certificates.json').write_text(json.dumps(out,indent=2));print('certificates',sum(len(r['cases']) for r in rows),len(geometry),len(sched))
