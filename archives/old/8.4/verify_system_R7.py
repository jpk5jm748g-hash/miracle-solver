"""Exact rational reference checks: all longitudinal sectors, coherent-channel code,
resource optimum. No foundry data or external solver."""
from fractions import Fraction as F
import json, math, platform
b=F(1,10**6)
de=37**2*(2+b)*b/(1-37*(2+b)*b)
dm=19**2*(21+b)*b/(1-19*(21+b)*b)
assert 38+de<39 and 20+dm<21
r=F(1550,42)**2/(39*21*(1+b)**2) # h<=21 nm, lambda*=1550 nm
beta=(r-1)/(r+1)
assert beta>F(6,25)
delta=F(1,1000); mix=delta/(F(6,25)-delta); low=delta+delta*mix
assert mix<F(4185,10**6) and low<F(1004185,10**9)
# Coherent product local channels, not an independent classical fault-event model.
def g(x): return 20*x*x+40*x**3+40*x**4+16*x**5
assert 20+40*F(1,20)+40*F(1,20)**2+16*F(1,20)**3<23
q=F(1,1000); assert q<F(1,92)
# q+23*x^2-x signs enclose the fixed points.
def comp(x):return q+23*x*x-x
rootlo=(F(1024,10**6),F(1025,10**6)); roothi=(F(4245,10**5),F(4246,10**5))
print('comparison', [(float(x),float(comp(x))) for x in (*rootlo,*roothi)])
# exact rational bisection on the two monotone halves
roots=[]
for a,c in [(F(0),F(1,46)),(F(1,46),F(1,23))]:
 assert comp(a)*comp(c)<0
 for _ in range(50):
  m=(a+c)/2
  if comp(m)*comp(a)>0:a=m
  else:c=m
 roots.append((a,c))
# Resource lower bound 1-half diamond distance, same illustrative budgets as R6.
# xi includes state-independent correct delivery and a conditional survivor-channel bound.
Ktot=F(10); gamma=D=F(1,100); xi=F(99,100)**2*F(995,1000)*F(999,1000)
eps=F(3,100); Amax=F(30); P2pi=F(15); Bmax=F(3,2)
As=Es=F(1); Ad=F(1,2); Ed=F(1,5)
def fail(B,M,ell):
    K=Ktot/(M*5**ell)
    s=1-xi*K*K/((K+gamma)**2+(B+2*D)**2)
    for _ in range(ell):s=q+g(s)
    return s
rows=[]
ell=0
while 5**ell*As<=Amax:
 s=5**ell; blocks=(s-1)//4; A=s*As+blocks*Ad; E=s*Es+blocks*Ed
 for M in range(1,int(Amax//A)+1):
  cap=min(Bmax,P2pi/(M*E)); p0=fail(F(0),M,ell)
  if p0>eps: rows.append(dict(M=M,ell=ell,feasible=False)); continue
  assert (1+2*5**ell)*eps<1
  l=F(0);h=cap
  if fail(cap,M,ell)<=eps:l=h=cap
  else:
   for _ in range(45):
    m=(l+h)/2
    if fail(m,M,ell)<=eps:l=m
    else:h=m
  Rlo=M*l*(1-fail(l,M,ell));Rhi=M*h*(1-fail(l,M,ell))
  rows.append(dict(M=M,ell=ell,feasible=True,Blo=str(l),Bhi=str(h),Rlo=str(Rlo),Rhi=str(Rhi),Rlo_display=float(Rlo),Rhi_display=float(Rhi)))
 ell+=1
feasible=[a for a in rows if a['feasible']]
best=max(feasible,key=lambda r:F(r['Rlo']))
assert all(F(best['Rlo'])>F(a['Rhi']) for a in feasible if a is not best)
result=dict(python=platform.python_version(),cutoff=dict(epsilon_max=39,mu_max=21,hmax_nm=21,lambda_star_nm=1550,frequency_relative_halfwidth=str(b),squared_ratio=str(r),squared_ratio_display=float(r),beta_lower='6/25',beta_display=float(beta),perturbation=str(delta),high_mode_ratio=str(mix),effective_low_form_error=str(low)),coherent_code=dict(q=str(q),threshold='1/92',fixed_point_intervals=[[str(a),str(c)] for a,c in roots],fixed_point_display=[[float(a),float(c)] for a,c in roots]),resource=dict(total=len(rows),feasible=len(feasible),best=best,rows=rows))
print(json.dumps(result,indent=2));open('system_R7.json','w').write(json.dumps(result,indent=2)+'\n')
