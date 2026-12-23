"""Float candidate generation only. Exact proof uses separate rational checks."""
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp
from core_cert_v4 import verify
from mode_cert_v4 import candidate
P=Path(__file__).resolve().parent
R=20
# Solve h''+3h'/r+(1-r²h²)h=0 with regular singular term exactly in BVP.
x=np.linspace(0,R,1001)
def fun(x,y):return np.vstack((y[1],-(1-x*x*y[0]**2)*y[0]))
def bc(a,b):return np.array([a[1],b[0]-1/R])
S=np.array([[0.,0.],[0.,-3.]])
h=1/np.sqrt(x*x+3)
sol=solve_bvp(fun,bc,x,np.vstack((h,-x*h**3)),S=S,tol=2e-11,max_nodes=40000)
print('core candidate',sol.success,sol.message,len(sol.x),flush=True)
assert sol.success
nodes=[F(0)]
# use fine rational mesh, approximately 2.5 times finer than V4
while nodes[-1]<R*R:
 s=float(nodes[-1]);d=min(.012*(1+s),.065*(s**.5+1));nodes.append(min(F(R*R),nodes[-1]+F(max(1,round(d*10**9)),10**9)))
def q(v):return F(format(float(v),'.16g'))
ys=[]
for i,s in enumerate(nodes):
 r=float(s)**.5;h,v=sol.sol(r);h=q(h)
 if i==0:v=-h/8;w=(h**3+h/8)/12
 else:
  if i==len(nodes)-1:h=F(1,R)
  v=q(v/(2*r));w=q(float(h)**3/4-(float(h)/4+2*float(v))/float(s))
 ys.append([str(h),str(v),str(w)])
c={'R':R,'nodes':list(map(str,nodes)),'jets':ys}
(P/'core_candidate_v6.json').write_text(json.dumps(c,separators=(',',':'))+'\n')
r=verify(c);print('core cert',r,flush=True);(P/'core_result_v6.json').write_text(json.dumps(r,indent=2)+'\n')
ms=[]
# reference V4 k and acoustic frequency; tighter candidates at fixed axial k
for l,k,target in [(0,0.3212541703439581,0.16384790275937486),(1,0.,0.32753307978407836)]:
 m=candidate(c,k,l,target);ms.append(m);print('mode candidate',l,m['omega'],flush=True)
# Tune the floating candidate to resonance; exact arithmetic decides all bounds.
a=ms[1];k=float(F(ms[0]['k']));w=float(F(ms[0]['omega']));target=float(F(a['omega']))/2;s=k*k
for i in range(2):
 s+=(target-w)*.7670121169662324;k=s**.5;m=candidate(c,k,0,target);w=float(F(m['omega']));print('tuning',k,w,target,w-target,flush=True)
ms[0]=m
(P/'mode_candidates_v6.json').write_text(json.dumps(ms,separators=(',',':'))+'\n')
