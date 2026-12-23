"""Nonlinear incompressible single-bubble Rayleigh-Plesset benchmark.
Illustrative water properties and prescribed polytropic gas, not a reactive cavitation model.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
rho=998.; mu=.001; sig=.072; p0=101325.; pv=2339.; R0=5e-6; kap=1.4; f=20e3; pg0=p0-pv+2*sig/R0; V0=4*np.pi*R0**3/3
E0=p0*V0; w=2*np.pi*f; T=4/f
# Independent variable s=wt, x=R/R0, u=dx/ds. Energy terms in E0.
def rhs(A):
    def fun(s,y):
        x,u,work,loss=y; R=R0*x; Rd=R0*w*u; ac=-A*np.sin(s)
        p=pg0*x**(-3*kap)+pv-p0-ac-2*sig/R-4*mu*Rd/R
        du=(p/(rho*R0**2*w*w)-1.5*u*u)/x
        dW=-ac*4*np.pi*R**2*R0*u/E0
        dD=16*np.pi*mu*R*Rd*Rd/(w*E0)
        return [u,du,dW,dD]
    return fun

def energy(x,u):
    R=R0*x; V=V0*x**3; Rd=R0*w*u
    return (2*np.pi*rho*R**3*Rd**2+4*np.pi*sig*R**2+(p0-pv)*V+pg0*V0*x**(3*(1-kap))/(kap-1))/E0

def main():
    rows=[]; fig,ax=plt.subplots(figsize=(6.4,3.2),layout='constrained')
    s=np.linspace(0,4*2*np.pi,4001)
    for A in [10000.,30000.,60000.,90000.]:
        sol=[]
        for rtol in [1e-8,1e-10]:
            a=solve_ivp(rhs(A),(0,s[-1]),[1,0,0,0],method='DOP853',rtol=rtol,atol=rtol*.01,t_eval=s,max_step=.025)
            assert a.success; sol.append(a.y)
        x,u,W,D=sol[-1]; residual=energy(x,u)-energy(1,0)-W+D
        rows.append(dict(amplitude_Pa=A,R_min_um=float(R0*1e6*x.min()),R_max_um=float(R0*1e6*x.max()),max_wall_speed_m_s=float(np.max(np.abs(R0*w*u))),dissipation_J=float(D[-1]*E0),work_J=float(W[-1]*E0),max_ledger_residual_scaled=float(np.max(abs(residual))),max_step_refinement_dx=float(np.max(abs(sol[-1][0]-sol[0][0])))))
        ax.plot(s/(2*np.pi),x,label=f'{A/1000:g} kPa')
    ax.set(xlabel='Acoustic cycles',ylabel='$R/R_0$');ax.legend(ncol=2);fig.savefig(ROOT/'figures/bubble.pdf');plt.close(fig)
    (ROOT/'results/bubble_energy.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
if __name__=='__main__': main()
