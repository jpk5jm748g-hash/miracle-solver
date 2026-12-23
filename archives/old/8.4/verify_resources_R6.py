"""Exact rational checks: dispersive gap, five-qubit syndromes, robust resource optimum."""
from fractions import Fraction as F
import json
from itertools import combinations
b=F(1,10**6)
de=37**2*(2+b)*b/(1-37*(2+b)*b)
dm=19**2*(21+b)*b/(1-19*(21+b)*b)
re=de/2; rm=dm*F(19,20)
lo=F(12,25)**2/((1-rm)*(1-re)); hi=F(49,100)**2/((1+rm)*(1+re))
wl=F(97,200)**2*(1-b)**2; wh=F(97,200)**2*(1+b)**2
assert 0<re<1 and 0<rm<1 and lo<wl<wh<hi
# Four independent commuting stabilizer generators and unique syndromes.
gens=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
def anti(a,b):return sum(x!=y and x!='I' and y!='I' for x,y in zip(a,b))%2
assert all(not anti(a,b) for a,b in combinations(gens,2))
syn={'IIIII':(0,0,0,0)}
for j in range(5):
 for p in 'XYZ':
  e='I'*j+p+'I'*(4-j); syn[e]=tuple(anti(e,g) for g in gens)
assert len(set(syn.values()))==16
# Exact finite certificate optimization. All inputs illustrative, not foundry data.
Ktot=F(10); gamma=D=F(1,100); xi=F(99,100)**2*F(995,1000)*F(999,1000)
q=F(1,1000); eps=F(3,100); Amax=F(30); P2pi=F(15); Bmax=F(3,2)
As=F(1); Ad=F(1,2); Es=F(1); Ed=F(1,5)
# R= MB*(1-s_ell)/(2pi), only guaranteed good-event throughput.
def fail(B,M,ell):
 s=5**ell; K=Ktot/(M*s)
 p=1-xi*K*K/((K+gamma)**2+(B+2*D)**2)
 for j in range(ell):
  p=q+(1-q)*(1-(1-p)**5-5*p*(1-p)**4)
 return p
rows=[]
ell=0
while 5**ell*As<=Amax:
 s=5**ell; d=(s-1)//4
 A=s*As+d*Ad; E=s*Es+d*Ed
 for M in range(1,int(Amax//A)+1):
  cap=min(Bmax,P2pi/(M*E)); p0=fail(F(0),M,ell)
  if p0>eps:
   rows.append(dict(M=M,ell=ell,feasible=False)); continue
  assert (1+2**(ell+1))*eps<1
  l=F(0); h=cap
  if fail(cap,M,ell)<=eps: l=h=cap
  else:
   for _ in range(40):
    mid=(l+h)/2
    if fail(mid,M,ell)<=eps:l=mid
    else:h=mid
  Rlo=M*l*(1-fail(l,M,ell)); Rhi=M*h*(1-fail(l,M,ell))
  rows.append(dict(M=M,ell=ell,feasible=True,Blo=str(l),Bhi=str(h),Rlo=str(Rlo),Rhi=str(Rhi),Rlo_display=float(Rlo),Rhi_display=float(Rhi)))
 ell+=1
feasible=[r for r in rows if r['feasible']]
best=max(feasible,key=lambda r:F(r['Rlo']))
assert all(F(best['Rlo'])>F(r['Rhi']) for r in feasible if r is not best)
result=dict(material={'b':str(b),'relative_e':float(re),'relative_m':float(rm),'gap_lo_lambda':float(lo),'frequency_lo_lambda':float(wl),'frequency_hi_lambda':float(wh),'gap_hi_lambda':float(hi)},syndromes={k:list(v) for k,v in syn.items()},total=len(rows),feasible=len(feasible),best=best,rows=rows)
print(json.dumps(result,indent=2));open('resources_R6.json','w').write(json.dumps(result,indent=2)+'\n')
