"""Exact all-gate finite-bias certificate via coefficient majorants."""
from fractions import Fraction as F
from pathlib import Path
import runpy,json
import numpy as np
P=Path(__file__).parent
D=runpy.run_path(str(P/'verify_v7_device.py'))
globals().update({k:D[k] for k in ['H2','N','M','muq','Tb','Lb','bb','dcert','solve2','B','c0','weights','optabs','site_gate','finite_cert','np']})
K=2500*H2.astype(object)-7081*np.eye(N,dtype=object)
Q=1681*(K@K)+(1681-2500)*5000**2*np.eye(N,dtype=object)
prev=1
for k in range(N-1):
    pivot=int(Q[k,k]); assert pivot>0
    for i in range(k+1,N):
        for j in range(i,N):
            num=int(Q[i,j])*pivot-int(Q[i,k])*int(Q[k,j]); a,rem=divmod(num,prev); assert rem==0
            Q[i,j]=a; Q[j,i]=a
    prev=pivot
assert Q[-1,-1]>0
for p in [2,3]:
    assert sum(Tb[p,q] for q in range(4)).h<4
    assert sum(Tb[p,q] for q in range(4) if p!=q).h < F(16,25)
    for q in range(4):
        if p!=q: assert (bb[p]-bb[q]).absmax() < F(57,100)
Lff=Lb[2:,2:]
rowinv=solve2(Lff,[B(1),B(1)])
assert all(v.l>0 and v.h<F(9,5) for v in rowinv)
Dall=dcert(list(range(N)))
offset=solve2(Lff,[sum(F(1,2)*(bb[p]*bb[p]-bb[q]*bb[q])*Dall[p,q] for q in range(4) if p!=q) for p in [2,3]])
W=[]
for s in range(M):
    Ds=dcert([2*s,2*s+1]); W.append(solve2(Lff,[-sum((bb[p]-bb[q])*Ds[p,q] for q in range(4) if p!=q) for p in [2,3]]))
cb=[offset[i].absmax()+sum(w[i].absmax() for w in W)/2 for i in range(2)]
cz=max(w[i].absmax() for w in W for i in range(2))
assert max(cb)<F(31,100); assert cz<F(1,10)
print('exact Green norm, row norm, b1 and derivative bounds PASS',*[float(x) for x in cb],float(cz),flush=True)
n=14
zero=[F(0)]*(n+1); one=zero[:];one[0]=F(1)
x=zero[:];x[1]=F(1)
def add(*aa):return [sum(a[i] for a in aa) for i in range(n+1)]
def scale(a,k):return [k*v for v in a]
def mul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(n+1)]
def geom(a):
    assert a[0]==0; y=one[:]
    for i in range(1,n+1):y[i]=sum(a[j]*y[i-j] for j in range(1,i+1))
    return y
G=F(41,50); LL=F(9,5); v=F(57,100); aa=F(4,5); c=F(31,100); czb=F(1,10)
base=zero[:]; base[0]=v
ac=zero[:]; ac[0]=aa

def calc(B):
    Q=scale(mul(x,add(one,scale(B,2))),G); K=geom(Q); DD=mul(Q,K)
    return DD,K

def phi(B):
    DD,K=calc(B)
    R=scale(mul(add(base,scale(B,2)),add(scale(DD,aa),mul(DD,DD))),4*LL)
    R[1]=c
    return R
Bcoef=zero[:]
for i in range(1,n+1):Bcoef[i]=phi(Bcoef)[i]
def psi(B,C):
    DD,K=calc(B)
    Dz=scale(mul(mul(x,add(one,scale(B,2),scale(C,2))),mul(K,K)),G)
    R=scale(add(scale(mul(C,add(scale(DD,aa),mul(DD,DD))),2),mul(mul(add(base,scale(B,2)),add(ac,scale(DD,2))),Dz)),4*LL)
    R[1]=czb
    return R
Ccoef=zero[:]
for i in range(1,n+1):Ccoef[i]=psi(Bcoef,Ccoef)[i]
r=F(3,100); BM=F(3,100); CM=F(1,5)
q=G*r*(1+2*BM); DD=q/(1-q)
assert c*r+4*LL*(v+2*BM)*(aa*DD+DD**2)-4*LL*v*aa*G*r < BM
Dz=G*r*(1+2*BM+2*CM)/(1-q)**2
assert czb*r+4*LL*(2*CM*(aa*DD+DD**2)+(v+2*BM)*(aa+2*DD)*Dz)-4*LL*v*aa*G*r < CM

def err(coef,M,t):return 2*(sum(coef[i]*t**(i-1) for i in range(3,n+1,2))+M/r*(t/r)**n)
t=F(1,100); E=err(Bcoef,BM,t); U=optabs.h+E
print('full gate normalized 1mV upper',float(U),'even remainder',float(E),flush=True)
wmin=min(min(abs(w.l),abs(w.h)) for w in weights)
best=None
for k in range(1,501):
    tt=F(k,10**6)
    if err(Ccoef,CM,tt)<F(2,5)*wmin and 2*err(Bcoef,BM,tt)<-2*c0.h:
        best=tt
assert best is not None and best>=F(1,10000)
Aopp=np.eye(4)[np.repeat(1-np.array(site_gate),2)]
opp,_,_=finite_cert(Aopp,np.repeat(1-np.array(site_gate),2),t)
base_even=D['out']['optimal_finite_even']; lower=-F(base_even['upper'])/t**2
assert lower>0 and opp.l>0
ratio=lower/U
result={'green_norm_upper':str(G),'inverse_inf_upper':str(LL),'b1_bounds':[str(vv) for vv in cb],'b1_transfer_upper':str(cz),'majorant_radius':str(r),'majorant_value':str(BM),'derivative_majorant_value':str(CM),'coefficients':[str(vv) for vv in Bcoef],'transfer_coefficients':[str(vv) for vv in Ccoef],'bias':str(t),'uniform_even_coefficient_error':str(E),'global_optimum_upper':str(U),'feasible_lower':str(lower),'relative_optimality_lower':str(ratio),'exact_optimum_t_max':str(best),'exact_optimum_value_error':str(err(Bcoef,BM,best)),'exact_optimum_transfer_error':str(err(Ccoef,CM,best)),'opposite_gate_even':opp.out()}
(P/'certificate_v9.json').write_text(json.dumps(result,indent=2)+'\n')
print('V9 PASS',json.dumps({k:float(F(result[k])) for k in ['global_optimum_upper','feasible_lower','relative_optimality_lower','exact_optimum_t_max','exact_optimum_value_error','exact_optimum_transfer_error']}), 'opposite',opp.out()['decimal'],flush=True)
