#!/usr/bin/env python3
"""Exact sampled OU transition for driven harmonic relative coordinate; discrete path quadrature."""
from pathlib import Path
import numpy as np, json
from scipy.linalg import expm
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
T=4.; w=2*np.pi; phi=4.921828490624009; ke=.03; alpha=.8; kappa=4.; gamma=2.
# units: t in microseconds, q and v dimensionless, lambda in inverse microseconds.
A=np.array([[0.,1.],[-kappa,-gamma]]); Sigma=np.diag([1/kappa,1.]); C0=1.27**2*.64*1.18*.29
rows=[]
for lam in [1.,20.,100.]:
    H=1/(kappa-(w/lam)**2+1j*gamma*w/lam)
    def mean(t): return np.real(H*np.exp(1j*(w*t+phi)))
    def km(t): return np.exp(alpha*mean(t))
    def ode(t,y): return [-(km(t)+ke)*y[0],km(t)*y[0]]
    ym=solve_ivp(ode,(0,T),[1.,0.],method='DOP853',rtol=1e-12,atol=1e-14).y[1,-1]
    for steps in [1000,2000]:
        n=4096;dt=T/steps;rng=np.random.default_rng(20261125+int(lam)+steps)
        M=expm(lam*A*dt); G=Sigma-M@Sigma@M.T; L=np.linalg.cholesky((G+G.T)/2)
        X=rng.normal(size=(n,2))*np.sqrt(np.diag(Sigma)); surv=np.ones(n); desired=np.zeros(n); esc=np.zeros(n)
        # left-point hazard; constant hazards integrated exactly over each timestep.
        for j in range(steps):
            k=np.exp(alpha*(X[:,0]+mean(j*dt))-alpha**2/(2*kappa)); tot=k+ke
            loss=surv*(-np.expm1(-dt*tot)); desired+=loss*k/tot; esc+=loss*ke/tot; surv-=loss
            X=X@M.T+rng.normal(size=(n,2))@L.T
        pad=np.sqrt(np.log(40)/(2*n)) # one two-sided 95% Hoeffding CI for one discrete estimator only
        defect_bound=C0/lam*(T+ke*T*T/2)
        row=dict(lambda_rate=lam,steps=steps,walkers=n,periodic_mean_amplitude=float(abs(H)),mean_rate_yield=float(ym),path_estimate=float(desired.mean()),path_standard_error=float(desired.std(ddof=1)/np.sqrt(n)),discrete_hoeffding95_halfwidth=float(pad),continuum_analytic_lower=float(max(0,ym-defect_bound)),continuum_analytic_upper=float(ym),continuum_gap_upper=float(defect_bound),ledger_error=float(np.max(abs(surv+desired+esc-1))))
        assert row['ledger_error']<1e-12 and np.min(desired)>=0 and np.max(desired)<=1+1e-12
        rows.append(row)
res=dict(rows=rows,tests='PASS',note='Synthetic harmonic dynamics; exact sampled OU transition in real arithmetic, ordinary float diagnostics. Left-point reaction hazard discretization is not interval-certified; Monte Carlo uncertainty is for the discrete estimator only. Analytic continuum bounds depend on the stated stationary covariance and Cox hazard model.')
(ROOT/'results/driven_md.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
