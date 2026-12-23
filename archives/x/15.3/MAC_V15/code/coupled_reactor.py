"""Synthetic reversible isomerization in a thermally coupled spherical bubble and
one-way driven periodic compartment reactor. Not the chemistry of Py--DMA.
All kinetic/thermal parameters are illustrative. Nonstiff numerical diagnostics.
"""
from pathlib import Path
import json, numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bubble_energy import rho,mu,sig,p0,pv,R0,V0,E0,w,pg0
ROOT=Path(__file__).resolve().parents[1]
Rg=8.31446261815324; T0=298.15; n=pg0*V0/(Rg*T0); cv=2.5*Rg
ed,eu=-4000.,2000.; ad,au=18000.,21000.; pref=1e8; ht=2500.; A=60000.; cycles=4; end=2*np.pi*cycles
# Reversible forward/backward barriers share a transition-state energy, equal degeneracy and cv.
def rates(T,g):
 return np.array([g*pref*np.exp(-ad/(Rg*T)),g*pref*np.exp(-(ad-ed)/(Rg*T)),(1-g)*pref*np.exp(-au/(Rg*T)),(1-g)*pref*np.exp(-(au-eu)/(Rg*T))])

def rhs(g):
 def fun(s,y):
  x,u,T,d,q,W,D,H=y; R=R0*x; Rd=R0*w*u; V=V0*x**3; p=pg0*(T/T0)/x**3; ac=-A*np.sin(s); a=1-d-q
  k=rates(T,g); dd=(k[0]*a-k[1]*d)/w; dq=(k[2]*a-k[3]*q)/w
  dV=4*np.pi*R*R*R0*u; heat=ht*4*np.pi*R*R*(T0-T)/w
  dT=(-p*dV+heat-n*(ed*dd+eu*dq))/(n*cv)
  du=((p+pv-p0-ac-2*sig/R-4*mu*Rd/R)/(rho*R0**2*w*w)-1.5*u*u)/x
  return [u,du,dT,dd,dq,-ac*dV/E0,16*np.pi*mu*R*Rd*Rd/(w*E0),heat/E0]
 return fun

def energy(y):
 x,u,T,d,q=y[:5]; R=R0*x;V=V0*x**3;Rd=R0*w*u
 return (2*np.pi*rho*R**3*Rd**2+4*np.pi*sig*R**2+(p0-pv)*V+n*(cv*T+ed*d+eu*q))/E0

def transport(bub,g,tol):
 # 24 periodic cells, conservative nearest-neighbor hops, local reversible conversion.
 # Target/side material removed into separately counted collection flags.
 M=24; phase=2*np.pi*np.arange(M)/M; adv=.5; diff=.1; kd=.3; ku=.3; ke=.005
 y0=np.zeros((3,M));y0[0,0]=1
 grid=np.linspace(0,2*np.pi,501); tt=bub.sol(grid)[2]; tt=tt-(tt[-1]-tt[0])*grid/(2*np.pi); tt[-1]=tt[0]; periodic=CubicSpline(grid,tt,bc_type="periodic")
 def fun(s,y):
  a,d,u=y[:-3].reshape(3,M); # drive from first bubble cycle, periodically repeated as an illustrative forcing
  T=periodic((s+phase)%(2*np.pi));k=rates(T,g)/w; jd=k[0]*a-k[1]*d;ju=k[2]*a-k[3]*u
  q=y[:-3].reshape(3,M);dr=adv*(np.roll(q,1,axis=1)-q)+diff*(np.roll(q,1,axis=1)+np.roll(q,-1,axis=1)-2*q)
  dr+=np.array([-jd-ju-ke*a,jd-kd*d,ju-ku*u]);return np.r_[dr.ravel(),kd*d.sum(),ku*u.sum(),ke*a.sum()]
 t=np.linspace(0,2*end,1001); sol=solve_ivp(fun,(0,t[-1]),np.r_[y0.ravel(),0,0,0],t_eval=t,rtol=tol,atol=tol*.01,max_step=.2,method='DOP853'); assert sol.success
 return sol

def main():
 rows=[];fig,ax=plt.subplots(figsize=(6.4,3.4),layout='constrained')
 for g in [.8848526472224186,.9486828955426005]:
  s=np.linspace(0,end,2001); init=[1,0,T0,0,0,0,0,0]
  bs=[solve_ivp(rhs(g),(0,end),init,t_eval=s,dense_output=True,rtol=r,atol=r*.01,max_step=.025,method='DOP853') for r in [1e-8,1e-10]];assert all(b.success for b in bs);b=bs[-1];x,u,T,d,q,W,D,H=b.y; resid=energy(b.y)-energy(np.array(init))-W+D-H
  assert min(x)>0 and min(T)>0 and min(d.min(),q.min(),(1-d-q).min())>-1e-9
  tr=[transport(b,g,r) for r in [1e-6,1e-8]]; z=tr[-1].y; lr=z.sum(axis=0)-1;assert z.min()>-1e-8
  rows.append(dict(gate=g,bubble_R_min_um=float(x.min()*R0*1e6),bubble_R_max_um=float(x.max()*R0*1e6),T_min_K=float(T.min()),T_max_K=float(T.max()),bubble_final_target=float(d[-1]),bubble_energy_residual_scaled=float(np.max(abs(resid))),bubble_refinement_scaled=float(np.max(abs(bs[0].y-bs[1].y)/np.array([1,1,T0,1,1,1,1,1])[:,None])),reactor_target=float(z[-3,-1]),reactor_side=float(z[-2,-1]),reactor_escape=float(z[-1,-1]),reactor_remaining=float(z[:-3,-1].sum()),reactor_mass_residual=float(np.max(abs(lr))),reactor_refinement=float(np.max(abs(z-tr[0].y)))))
  ax.plot(tr[-1].t/(2*np.pi),z[-3],label=f'gate {g:.4f}')
 ax.set(xlabel='Drive cycles (illustrative)',ylabel='Collected target fraction',ylim=(0,1));ax.legend();fig.savefig(ROOT/'figures/coupled_reactor.pdf');plt.close(fig)
 (ROOT/'results/coupled_reactor.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
