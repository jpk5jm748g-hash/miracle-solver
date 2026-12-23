"""Interval Taylor certificate for the deterministic three-junction RCSJ model.
Exact decimal inputs; mpmath.iv outward interval operations; global Euclidean
error via logarithmic norm <=1. No physical or stochastic parameter uncertainty.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps = 42
I=iv.mpf; N=3; b=I('0.55'); k=I('0.4'); beta=I('0.5'); h=I('0.05')
D=((1,-1,0),(-1,2,-1),(0,-1,1)); order=12
p0=iv.atan2(b,iv.sqrt(1-b*b)); y0=[p0]*N+[I(0)]*N

def upper(x): return x.b

def mid(x): return x.mid

def norm_bound(xs): return upper(iv.sqrt(sum((upper(abs(x))**2 for x in xs),I(0))))

def field(y,u):
 p,v=y[:N],y[N:]; return v+[(b+u[j]-iv.sin(p[j])-k*sum(D[j][l]*p[l] for l in range(N))-v[j])/beta for j in range(N)]

def coeff(y,u,nmax):
 p=[y[:N]]; v=[y[N:]]; s=[[iv.sin(x) for x in p[0]]]; c=[[iv.cos(x) for x in p[0]]]
 for n in range(nmax):
  p.append([x/(n+1) for x in v[n]])
  v.append([((b+u[j] if n==0 else I(0))-s[n][j]-k*sum(D[j][l]*p[n][l] for l in range(N))-v[n][j])/(beta*(n+1)) for j in range(N)])
  s.append([sum((l+1)*p[l+1][j]*c[n-l][j] for l in range(n+1))/(n+1) for j in range(N)])
  c.append([-sum((l+1)*p[l+1][j]*s[n-l][j] for l in range(n+1))/(n+1) for j in range(N)])
 return [p[n]+v[n] for n in range(nmax+1)]

def fmt(x): return str(x)
def certify():
 center=[mid(x) for x in y0]; r=norm_bound([x-c for x,c in zip(y0,center)]); largest=I(0); rows=[]
 capture_snapshot=None
 for step in range(360):
  u=[I('1.2') if step<100 else I(0),I(0),I(0)]
  # A strict first-exit box for the exact trajectory started at center.
  box=[x+I(['-0.25','0.25']) for x in center[:N]]+[x+I(['-0.6','0.6']) for x in center[N:]]
  enclosure=[x+I([0,1])*h*d for x,d in zip(center,field(box,u))]
  assert all(z.a>w.a and z.b<w.b for z,w in zip(enclosure,box)),step
  p=coeff(center,u,order); rem=coeff(box,u,order+1)[-1]
  y=[sum((p[n][j]*h**n for n in range(order+1)),I(0))+rem[j]*h**(order+1) for j in range(2*N)]
  new=[mid(x) for x in y]; defect=norm_bound([x-c for x,c in zip(y,new)])
  if defect>largest: largest=defect
  r=upper(iv.exp(h)*r+defect); center=new
  if step==339: capture_snapshot=(center[:],r)
  if step%20==19: rows.append({'step':step+1,'radius':fmt(r)})
 # Actual solution lies in Euclidean ball; use enclosing component intervals.
 center18,r18=center[:],r
 center,r=capture_snapshot
 y=[x+I([-1,1])*r for x in center]; p,v=y[:N],y[N:]
 q=p0+2*iv.pi; lo=iv.pi-p0; hi=3*iv.pi-p0
 barrier=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b))
 H=beta/2*sum(x*x for x in v)+sum(iv.cos(q)-iv.cos(x)-b*(x-q) for x in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(N-1))
 assert all(x.a>lo.b and x.b<hi.a for x in p)
 assert H.b<barrier.a
 out={'status':'PASS: interval-enclosed deterministic capture at normalized time 17','step_count':340,'extended_step_count':360,'step':'0.05','Taylor_order':order,'log_norm_upper':1,'largest_local_defect':fmt(largest),'initial_and_step_radius_trace_through_18':rows,'final_radius':fmt(r),'final_phase_intervals':[fmt(x) for x in p],'final_velocity_intervals':[fmt(x) for x in v],'energy_over_EJ':fmt(H),'barrier_over_EJ':fmt(barrier),'scope':'mpmath.iv numerical interval certificate; exact decimal parameter model; no hardware PDK or noise.'}
 # Uniform return certificate for initial Euclidean ball radius 1e-10.
 R0=I('1e-10'); R18=upper(r18+iv.exp(I(18))*R0)
 y18=[x+I([-1,1])*R18 for x in center18]; p18,v18=y18[:N],y18[N:]
 x18=[x-q for x in p18]; d=I('0.4')
 H18=beta/2*sum(x*x for x in v18)+sum(iv.cos(q)-iv.cos(x)-b*(x-q) for x in p18)+k/2*sum((p18[j+1]-p18[j])**2 for j in range(N-1))
 Uplus=iv.cos(q)-iv.cos(q+d)-b*d; Uminus=iv.cos(q)-iv.cos(q-d)+b*d
 assert all(abs(x).b<d.a for x in x18)
 assert H18.b<Uplus.a and H18.b<Uminus.a
 # Hessian >=0.5 throughout local phase cube; Hessian <=2.2 globally.
 assert iv.cos(p0+d).a>I('0.5').b and iv.cos(p0-d).a>I('0.5').b
 W18=H18+I('0.25')*sum(x*v for x,v in zip(x18,v18))+I('0.25')*sum(x**2 for x in x18)
 bound=upper(iv.sqrt(8*W18.b*iv.exp(-I('0.25')/I('1.475')*I(320-18))))
 assert bound<R0.a
 out['uniform_repeated_cycle']={'initial_radius':fmt(R0),'normalized_cycle_period':320,'entry_time':18,'entry_radius':fmt(R18),'entry_energy_upper':fmt(H18.b),'local_boundary_energy_lower':[fmt(Uplus.a),fmt(Uminus.a)],'entry_Lyapunov_upper':fmt(W18.b),'end_radius_upper':fmt(bound),'status':'PASS: translated ball maps strictly into itself; repeatable deterministic pulse-count contract'}
 return out
if __name__=='__main__':
 out=certify(); path=Path(__file__).resolve().parents[1]/'data'/'interval_certificate.json';path.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
