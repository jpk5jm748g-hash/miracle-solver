#!/usr/bin/env python3
"""Global interval enclosure of a joint voltage/filter relaxation, with a lossy cell.
Continuous energy band; no assertion of material realizability of arbitrary filters.
"""
import json, math, sys, platform
from pathlib import Path
import numpy as np
import mpmath as mp
iv=mp.iv; iv.dps=40
ROOT=Path(__file__).resolve().parent
I=lambda s:iv.mpf(str(s)); D=lambda x:np.nextafter(x,-np.inf); U=lambda x:np.nextafter(x,np.inf)
def pair(v):return D(float(v.a)),U(float(v.b))
N=256; M=5*N; # grid .05/N, voltage through .25 eV
B=I('.8'); R0=I('1e-6'); Paux=I(500); Qb=I(10000)
e=I('1.602176634e-19'); h=I('6.62607015e-34'); kb=I('1.380649e-23'); th=kb*1000/e; tc=kb*300/e
C=I('1e14')/(2*iv.pi)*I('.05')*e/h; pscale=e*C
step=I('.05')/N; E=lambda i:I('.30')+step*i; mu=lambda j:step*j
occ=lambda x,t:1/(iv.exp(x/t)-1)
hot=np.array([pair(occ(E(i),th)) for i in range(N+1)])
cold=np.array([pair(occ(E(i),tc)) for i in range(-M,N+1)])
vs=np.array([pair(mu(j)) for j in range(M+1)])
loss=np.array([pair(mu(j)*R0*(iv.exp(mu(j)/tc)-1)) for j in range(M+1)])

def weights(j,cell=True):
    # upper bound on w=mu*[n_h-n_c]_+ for all E and voltage in each cell
    c=cold[M-j:M-j+N+1]; jhi=np.maximum(0,U(hot[:-1,1]-c[1:,0])); return np.where(jhi>0,U(vs[j+int(cell),1]*jhi),0.)

def threshold(w):
    s=np.sort(w[w>0])[::-1]; n=len(s)
    if n==0:return 0.,0
    log=np.cumsum(np.log(s)); budget=float(B.a)*N
    for m in range(1,n+1):
        lam=math.exp((log[m-1]-budget)/m)
        if m==n or lam>=s[m]:return lam,m
    raise RuntimeError

def exact_opt_upper(w):
    s=np.sort(w[w>0])[::-1]; n=len(s)
    if n==0:return 0.
    lam0,m=threshold(w); p=iv.mpf(1); tot=iv.mpf(0)
    for z in s[:m]:
        v=iv.mpf(float(z));p*=v;tot+=v
    lam=iv.exp((iv.ln(p)-B*N)/m)
    if lam.b<=iv.mpf(float(s[m-1])) and (m==n or lam.a>=iv.mpf(float(s[m]))):
        return U(float(((tot-m*lam)/N).b))
    # rigorous weak-dual fallback if threshold comparison is too close to certify
    l=iv.mpf(float(lam0)); total=l*B
    for z in s:
        v=iv.mpf(float(z));
        if v.a>l.b:total+=(v-l-l*iv.ln(v/l))/N
    return U(float(total.b))

def feasible(j):
    c=cold[M-j:M-j+N+1]; jj=np.maximum(0,((hot[:-1,0]+hot[1:,1]-c[:-1,1]-c[1:,0])/2)); w=jj*float(mu(j).a)
    lam,m=threshold(w); tau=np.maximum(0,1-lam/np.maximum(w,1e-300))*(1-1e-7)
    cost=iv.mpf(0); f=iv.mpf(0); q=iv.mpf(0)
    # ensure strictly forward on the entire energy cell; discard any ambiguous cell
    for i in range(N):
        jlo=D(hot[i+1,0]-c[i,1]); jhi=U(hot[i,1]-c[i+1,0]);
        if jlo<=0:tau[i]=0.
        t=iv.mpf(float(tau[i])); cost-=iv.ln(1-t)/N; net=iv.mpf([float(max(0,jlo)),float(max(0,jhi))]); f+=t*net/N
        q+=t*net*iv.mpf([D(float(E(i).a)),U(float(E(i+1).b))])/N
    assert cost.b<=B.a
    v=mu(j); P=pscale*v*(f-R0*(iv.exp(v/tc)-1))-Paux; Q=pscale*q+Qb; eta=P/Q
    return dict(j=j,mu_eV=float(v.a),P_interval_W_m2=[D(float(P.a)),U(float(P.b))],Qhot_interval_W_m2=[D(float(Q.a)),U(float(Q.b))],eff_interval=[D(float(eta.a)),U(float(eta.b))],budget_cost_upper=U(float(cost.b)),tau=[float(t) for t in tau])

if __name__=='__main__':
    # Bound all voltage cells by integrating a cellwise constant weight majorant.
    # All operations producing majorants are outward binary64 or interval arithmetic.
    upper=[]; approx=[]
    for j in range(M):
        w=weights(j); lam,m=threshold(w); approx.append(float(mu(j).a)*0+np.maximum(0,w-lam).mean()-loss[j,0]);
        F=exact_opt_upper(w); up=pscale*(iv.mpf(float(F))-iv.mpf(float(loss[j,0])))-Paux;upper.append(U(float(up.b)))
    bestj=int(np.argmax(approx)); candidates=[feasible(j) for j in range(max(0,bestj-3),min(M,bestj+4))]; best=max(candidates,key=lambda v:v['P_interval_W_m2'][0]); L=best['P_interval_W_m2'][0]; H=max(upper)
    possible=[j for j,x in enumerate(upper) if x>=L]; assert H>=L and possible
    tau=best.pop('tau');out={'scope':'global relaxed continuum spectral-filter and voltage problem; no causal material realization claimed','energy_band_eV':[.30,.35],'Th_K':1000,'Tc_K':300,'normalized_log_budget':.8,'energy_cells':N,'voltage_cells':M,'R0':1e-6,'aux_W_m2':500,'bypass_W_m2':10000,'K_m_inv':1e7,'best_feasible':best,'global_optimum_W_m2_interval':[L,H],'all_global_maximizers_voltage_enclosure_eV':[D(float(mu(min(possible)).a)),U(float(mu(max(possible)+1).b))],'tau_piecewise_constant':tau,'environment':{'python':sys.version,'numpy':np.__version__,'mpmath':mp.__version__,'platform':platform.platform()}}
    (ROOT/'tpv_joint_certificate_v4.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps({k:v for k,v in out.items() if k!='tau_piecewise_constant'},indent=2))
