import numpy as np,json
from scipy.integrate import trapezoid
from numba import njit
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.signal import find_peaks
from pathlib import Path
from scipy.constants import epsilon_0
BASE=Path(__file__).resolve().parents[1]
V,I,*_=np.loadtxt(BASE/'data/iv_sp.csv',delimiter=',',skiprows=1).T
F=CubicSpline(V,I*1e3); C=12.5*epsilon_0*.49e-12/8e-9*1e15; Cp=1.7; R=5.; Gl=1.5

@njit
def f_eval(u,knots,coef):
    j=max(0,min(len(knots)-2,np.searchsorted(knots,u)-1)); x=u-knots[j]
    return ((coef[0,j]*x+coef[1,j])*x+coef[2,j])*x+coef[3,j]

@njit
def rhs(y,Vs,L,C,Cp,R,G,knots,coef):
    v,u,i=y; j=(v-u)*1000/R
    return np.array([(i-j-G*(v-Vs))/Cp,(j-f_eval(u,knots,coef))/C,1000*(Vs-v)/L])

@njit
def rk(y0,dt,n,Vs,L,C,Cp,R,G,knots,coef):
    out=np.empty((3,n+1));out[:,0]=y0;y=y0.copy()
    for i in range(n):
        a=rhs(y,Vs,L,C,Cp,R,G,knots,coef); b=rhs(y+.5*dt*a,Vs,L,C,Cp,R,G,knots,coef)
        c=rhs(y+.5*dt*b,Vs,L,C,Cp,R,G,knots,coef); d=rhs(y+dt*c,Vs,L,C,Cp,R,G,knots,coef)
        y=y+dt/6*(a+2*b+2*c+d);out[:,i+1]=y
    return out

def simulate(u0=.22,f0=.45,Gr=10.,C=C,Cp=Cp,R=R,tend=400,step=.02,rtol=2e-8):
    # V, mA, ps, fF, pH, mS, mW; bias via L, ideal DC-blocked output referenced to bias
    i0=F(u0); Vs=u0+R*i0/1000; L=1000/(2*np.pi*f0)**2/(C+Cp); G=Gr+Gl
    def rhs(t,y):
        v,u,i=y; j=(v-u)*1000/R
        return [(i-j-G*(v-Vs))/Cp,(j-F(u))/C,1000*(Vs-v)/L]
    jac=np.array([[-(1000/R+G)/Cp,1000/R/Cp,1/Cp],[1000/R/C,-(1000/R+F(u0,1))/C,0],[-1000/L,0,0]])
    eig=np.linalg.eigvals(jac)
    dt=min(step,.004) if rtol>=1e-8 else min(step,.002 if rtol>=1e-9 else .001)
    n=round(tend/dt); t=np.linspace(0,tend,n+1); v,u,i=rk(np.array([Vs+1e-5,u0,i0]),tend/n,n,Vs,L,C,Cp,R,G,F.x,F.c)
    if not np.all(np.isfinite(v)): return None
    p=find_peaks(v,prominence=1e-7)[0]; p=p[t[p]>tend*.65]
    if len(p)<3: return None
    s=slice(p[0],p[-1]+1); t=t[s]; v=v[s];u=u[s];i=i[s]; j=(v-u)*1000/R; dur=t[-1]-t[0]
    avg=lambda x: float(trapezoid(x,t)/dur)
    pd=Vs*(i-G*(v-Vs)); pr=Gr*(v-Vs)**2; pl=Gl*(v-Vs)**2; ps=R*j*j/1000; pq=u*F(u)
    # stored energy fJ = .5 C_fF V^2 + .5 L_pH (mA)^2*1e-3; mW*ps=fJ
    U=.5*Cp*v*v+.5*C*u*u+.5*L*i*i/1000
    residual=avg(pd-pr-pl-ps-pq)-(U[-1]-U[0])/dur
    if u.min()<V[0] or u.max()>V[-1]: return None
    out=dict(bias_internal_V=u0,bias_supply_V=Vs,nominal_THz=f0,L_pH=L,C_fF=C,Cp_fF=Cp,Rs_ohm=R,Gr_mS=Gr,Gl_mS=Gl,frequency_THz=(len(p)-1)/dur,dc_mW=avg(pd),port_mW=avg(pr),passive_mW=avg(pl),series_mW=avg(ps),transport_mW=avg(pq),storage_mW=float((U[-1]-U[0])/dur),ledger_residual_mW=residual,efficiency=avg(pr)/avg(pd),vpp_V=float(np.ptp(v)),umin_V=float(u.min()),umax_V=float(u.max()),max_real_eig_per_ps=float(eig.real.max()),cycle_amplitude_drift_V=float(abs(v[0]-v[-1])))
    return out,np.column_stack([t-t[0],v,u,i,pd,pr,pl,ps,pq,U])
if __name__=='__main__':
    rows=[]
    for u in [.20,.21,.22,.23,.24]:
      for f in [.25,.45,.65,.85]:
       for g in [4.,8.,12.,16.,20.]:
        r=simulate(u,f,g,tend=100,step=.025,rtol=1e-6)
        if r and r[0]['cycle_amplitude_drift_V']<1e-4 and r[0]['efficiency']>1e-5 and r[0]['vpp_V']>1e-3: rows.append(r[0])
    import csv
    with open(BASE/'data/design_sweep.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    best=max(rows,key=lambda r:r['efficiency']); bestp=max(rows,key=lambda r:r['port_mW']); print('best grid eta',best,'best power',bestp,flush=True)
    out,trace=simulate(best['bias_internal_V'],best['nominal_THz'],best['Gr_mS'],tend=240,step=.01,rtol=2e-9)
    fine,tracef=simulate(best['bias_internal_V'],best['nominal_THz'],best['Gr_mS'],tend=240,step=.005,rtol=2e-10)
    out['refinement_eff_abs']=abs(out['efficiency']-fine['efficiency']);out['refinement_f_THz_abs']=abs(out['frequency_THz']-fine['frequency_THz']);out['grid_best_power_mW']=bestp['port_mW'];out['grid_valid_oscillations']=len(rows)
    json.dump(out,open(BASE/'data/oscillator.json','w'),indent=2); np.savetxt(BASE/'data/oscillator_trace.csv',tracef,delimiter=',',header='t_ps,v_V,u_V,i_mA,Pdc_mW,Pradport_mW,Ploss_mW,Prs_mW,Ptransport_mW,U_fJ',comments='')
    print('refined',out)
