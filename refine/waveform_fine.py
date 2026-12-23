#!/usr/bin/env python3
"""Section 2.2 (p. 164): finer feasible waveforms for the R07/R08 exchange problem.
Floating SLSQP only proposes knots (as in NMQ_R10/code/r08_candidate.py, same constraints);
every reported lower bound is the exact fixed-point certificate candidate() of r08_exchange.py."""
import sys,json,runpy,time
import numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize
code=sys.argv[1]; ns=[int(x) for x in sys.argv[2].split(',')]
C=runpy.run_path(code+'/r08_candidate.py'); X=runpy.run_path(code+'/r08_exchange.py')
obj=C['objective']; cert=X['candidate']
d=json.load(open(code+'/../data/r08_candidates.json')); last=d[-1]
prior=np.array(last['numerators'])/last['den']
for n in ns:
    t0=time.time(); h=3/n
    knots=lambda p:np.r_[0,p[:-1],0]
    en=lambda p:h*np.sum(knots(p)[:-1]**2+knots(p)[:-1]*knots(p)[1:]+knots(p)[1:]**2)/3
    f=lambda p:np.array([obj(knots(p),dd,16) for dd in (0.,.6)])
    k=np.interp(np.linspace(0,3,n+1),np.linspace(0,3,len(prior)),prior)
    r=minimize(lambda p:-p[-1],np.r_[k[1:-1],.93],method='SLSQP',bounds=[(0,2)]*(n-1)+[(0,1)],
        constraints=[{'type':'ineq','fun':lambda p:4.3-en(p)},{'type':'ineq','fun':lambda p:2*h-np.abs(np.diff(knots(p)))},{'type':'ineq','fun':lambda p:f(p)-p[-1]}],
        options={'maxiter':300,'ftol':1e-12})
    prior=knots(r.x); den=19200000*(n//48 if n>=48 else 1)
    v=np.floor(prior*.999999*den+1e-8).astype('int64')
    out=cert([F(int(a),den) for a in v])
    print('WAVEFORM',json.dumps(dict(n=n,optimizer=str(r.message),lower=out['lower'],lower_exact=out['lower_exact'],energy=out['energy_exact'],seconds=round(time.time()-t0))),flush=True)
