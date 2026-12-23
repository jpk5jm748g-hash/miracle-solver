#!/usr/bin/env python3
"""Reproduce R01: high precision ring spectrum, Dicke cascade, channel Gramians and cavity optimum.
Numerical cross-checks, not interval certificates. All frequencies in units of Gamma0.
"""
import json, csv, pathlib, platform
import mpmath as mp
import numpy as np
import scipy
from scipy.linalg import expm, solve_continuous_lyapunov, svdvals
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parent

def spectrum(N,dps=90):
    with mp.workdps(dps):
        x=2*mp.pi/5
        def gamma(z):
            return mp.mpf(1) if z==0 else mp.mpf('1.5')*(mp.sin(z)/z+mp.cos(z)/z**2-mp.sin(z)/z**3)
        col=[gamma(2*x*mp.sin(mp.pi*j/N)) for j in range(N)]
        ev=[mp.fsum(col[j]*mp.cos(2*mp.pi*m*j/N) for j in range(N)) for m in range(N)]
        bound=N*x**N/mp.factorial(N//2)**2
        assert min(ev)>0 and ev[N//2]<=bound and abs(sum(ev)-N)<mp.mpf(10)**(-dps+8)
        return dict(N=N,bright=mp.nstr(ev[0],20),dark=mp.nstr(ev[N//2],20),minimum=mp.nstr(min(ev),20),bound=mp.nstr(bound,20),trace_residual=mp.nstr(abs(sum(ev)-N),5))

rows=[spectrum(n) for n in (4,8,12,16,24,32)]
# Cross-precision relative agreement (not a rigorous rounding enclosure).
mp.mp.dps=90
precision=max(abs(mp.mpf(r['dark'])/mp.mpf(spectrum(r['N'],70)['dark'])-1) for r in rows)
with (P/'ring_spectrum.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Exact finite-state Dicke pure-death master equation from full inversion.
N=32
rates=np.array([n*(N-n+1) for n in range(N+1)],float)
A=np.diag(-rates)
for n in range(1,N+1): A[n-1,n]=rates[n]
p0=np.eye(N+1)[:,N]
times=np.linspace(0,0.6,241)
ps=np.array([expm(A*t)@p0 for t in times])
flux=ps@rates
assert np.min(ps)>-1e-12 and np.max(abs(ps.sum(1)-1))<1e-12
assert max(flux)<=max(rates)+1e-10
# Finite-time photon collection and storage example; noncommuting H and decay.
H=np.array([[0,.3],[.3,.2]],complex)
K=np.diag([2.,.0]); L=np.diag([.2,.1]); D=K+L
B=-1j*H-D/2
Q=solve_continuous_lyapunov(B.conj().T,-K)
Ql=solve_continuous_lyapunov(B.conj().T,-L)
T=.7; S=expm(B*T); QT=Q-S.conj().T@Q@S
qev=np.linalg.eigvalsh(QT); smax=svdvals(S)[0]**2
assert np.linalg.norm(Q+Ql-np.eye(2))<1e-12
assert np.linalg.norm(B.conj().T@Q+Q@B+K)<1e-12
assert smax<=np.exp(-min(np.linalg.eigvalsh(D))*T)+1e-12
# Cavity exact formula versus independent Lyapunov solve.
cavity=[]
for g in (1.,10.,100.):
    gam=1.; k=2*g
    M=np.array([[-gam/2,-1j*g],[-1j*g,-k/2]],complex)
    C=np.diag([0.,k]); W=solve_continuous_lyapunov(M.conj().T,-C)
    exact=(2*g/(2*g+gam))**2
    assert abs(W[0,0].real-exact)<1e-12
    cavity.append(dict(g_over_gamma=g,kappa_over_gamma=k,eta=exact,residual=float(np.linalg.norm(M.conj().T@W+W@M+C))))
fig,ax=plt.subplots(figsize=(6.1,3.5)); ns=[r['N'] for r in rows]
ax.semilogy(ns,[float(r['dark']) for r in rows],'o-',label='Alternating ring mode')
ax.semilogy(ns,[float(r['bound']) for r in rows],'s--',label='Proved upper bound')
ax.set(xlabel='Number of emitters N',ylabel='Decay rate / single-emitter rate');ax.grid(True,which='both',alpha=.22);ax.legend();fig.tight_layout();fig.savefig(P/'ring.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.3));ax.plot(times,flux,label='Exact Dicke cascade (mean)');ax.axhline(max(rates),ls='--',label='Operator bound');ax.axhline(N,ls=':',label='Initial flux');ax.set(xlabel='Time × single-emitter rate',ylabel='Photon flux / single-emitter rate');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(P/'dicke.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.3)); xs=np.logspace(-2,3,500)
for g in (1.,10.,100.):
    ax.semilogx(xs,xs/(xs+1)*4*g*g/(4*g*g+xs),label=f'g / gamma = {g:g}');ax.plot(2*g,(2*g/(2*g+1))**2,'o')
ax.set(xlabel='Cavity linewidth / atomic loss rate',ylabel='Collection probability',ylim=(0,1.03));ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(P/'cavity.pdf');plt.close(fig)
result=dict(versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),ring=rows,relative_70_vs_90_20_digit_output=str(precision),dicke=dict(N=N,grid_peak=float(max(flux)),operator_bound=float(max(rates)),grid_peak_time=float(times[np.argmax(flux)]),max_normalization_error=float(max(abs(ps.sum(1)-1)))),gramian=dict(T=T,max_collection=float(qev[-1]),max_survival=float(smax),ledger_residual=float(np.linalg.norm(Q+Ql-np.eye(2))),lyapunov_residual=float(np.linalg.norm(B.conj().T@Q+Q@B+K))),cavity=cavity)
(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
