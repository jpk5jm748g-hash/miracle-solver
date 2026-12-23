#!/usr/bin/env python3
"""Reproduce analytic-model checks. Not a Maxwell or full-QED solver."""
from pathlib import Path
import csv, json, math, platform
import numpy as np
import scipy
from scipy.special import jv, gammaln
from scipy.linalg import eigh_tridiagonal
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
mp.mp.dps=65
MC2=mp.mpf('510998.95') # eV; rounded input parameter
HBAR=mp.mpf('6.582119569e-16') # eV s; rounded input parameter
PHOTON=mp.mpf('1')

def momentum(K): return mp.sqrt(K*(K+2*MC2)) # pc in eV

def recoils(K, M):
    K=mp.mpf(str(K)); p0=momentum(K); p1=momentum(K-PHOTON); Q=p0-p1
    D=[mp.sqrt(MC2**2+(p0-j*Q)**2)-(MC2+K)+j*PHOTON for j in range(M+2)]
    assert abs(D[1])<mp.mpf('1e-50') and all(D[j+1]-D[j]>D[j]-D[j-1] for j in range(1,M+1))
    return Q,D

def evolve(diag, coupling, t):
    w,V=eigh_tridiagonal(np.asarray(diag,float),np.asarray(coupling,float))
    return V@(np.exp(-1j*w*t)*V[0,:])

def boundary_bound(M,x):
    return math.exp(math.log(math.sqrt(M+1)*x)+x*x/2+M*math.log(x)-0.5*gammaln(M+1))

def block_bound(A,C,gap,t):
    if gap<=0: return None
    q=min(1.,C/gap*(2+t*(A+C)))
    return min(2.,q*math.sqrt(1+(t*C)**2))

M=36; x=math.pi/2
rows=[]
for K in [100,1000,10000,200000]:
    Q,D=recoils(K,M+1); delta=D[2]
    for ratio in [0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.5]:
        g=mp.mpf(str(ratio))*delta
        # dimensionless H/g; t*g=pi/2. Couplings and recoil exact within scalar ladder.
        d=[float(z/g) for z in D[:M+1]]; off=np.sqrt(np.arange(1,M+1))
        psi=evolve(d,off,x)
        low=evolve([float(z/g) for z in D[1:M+2]],off,x)
        # Ideal amplitudes in separate resonant and off-resonant sectors.
        errhi=float(np.linalg.norm(psi+1j*np.eye(1,M+1,1)[0])); errlo=float(np.linalg.norm(low-np.eye(1,M+1,0)[0]))
        bh=block_bound(1.,math.sqrt(2),1/ratio-2*math.sqrt(3),x)
        bl=block_bound(0.,1.,1/ratio-2*math.sqrt(2),x)
        tail=boundary_bound(M,x)
        assert abs(np.vdot(psi,psi).real-1)<2e-11
        assert abs(np.vdot(low,low).real-1)<2e-11
        # Energy expectation in units of g, including interaction.
        ed=float(np.dot(np.abs(psi)**2,d)+2*np.real(np.vdot(psi[:-1],off*psi[1:])))
        assert abs(ed)<2e-9
        if bh is not None: assert errhi<=bh+tail+1e-10
        if bl is not None: assert errlo<=bl+tail+1e-10
        # Entanglement after pi/4 pulse in upper sector, Schmidt basis indexed by j.
        bell=evolve(d,off,x/2); probs=np.abs(bell)**2; pp=probs[probs>0]
        entropy=float(-np.sum(pp*np.log2(pp)))
        # Entanglement fidelity for ideal isometry with target electron reset, optical phase corrected.
        # only the two correct joint-state amplitudes contribute to overlap with ideal Choi state.
        joint_choi=float(abs((low[0]+1j*psi[1])/2)**2)
        rows.append(dict(K_eV=K,photon_eV=1,pc_step_eV=float(Q),delta2_eV=float(delta),g_over_delta=ratio,g_eV=float(g),pulse_ps=float(mp.pi*HBAR/(2*g)*10**12),P1=float(abs(psi[1])**2),P_leak=float(np.sum(abs(psi[2:])**2)),low_vac=float(abs(low[0])**2),joint_choi_overlap=joint_choi,bell_entropy_bits=entropy,hi_state_error=errhi,lo_state_error=errlo,hi_analytic_bound=bh,lo_analytic_bound=bl,energy_residual_in_g=ed,tail_bound=tail))
with open(ROOT/'recoil_scan.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

n=np.arange(-100,101); pin=[]
for r in [.1,.5,1.,2.,4.,8.]:
    P=jv(n,2*r)**2; norm=float(P.sum()); mean=float(n@P); var=float(n**2@P)
    assert abs(norm-1)<2e-13 and abs(mean)<2e-13 and abs(var-2*r*r)<2e-10
    pin.append(dict(r=r,normalization=norm,mean=mean,variance=var,expected_variance=2*r*r))
# Poisson vacuum limit; exact optimum is analytical, sampled confirmation.
lam=np.linspace(0,10,10001); one=lam*np.exp(-lam); idx=np.argmax(one)
assert lam[idx]==1 and abs(one[idx]-math.exp(-1))<1e-15
# Gaussian overlap and finite-ring geometric sum identity.
for s in [.05,.2,1.,3.]:
    integ=mp.quad(lambda z: mp.exp(-(z*z+(z-1)**2)/(4*s*s))/(mp.sqrt(2*mp.pi)*s),[-mp.inf,0,.5,1,mp.inf])
    assert abs(float(integ)-math.exp(-1/(8*s*s)))<1e-13
for r in [.0,.5,.99,1.]:
    for ph in [0,.3,1.,math.pi]:
        z=r*np.exp(1j*ph); sm=sum(z**j for j in range(20)); closed=(1-z**20)/(1-z) if z!=1 else 20
        assert abs(sm-closed)<1e-12
        assert abs(sm)<=sum(r**j for j in range(20))+1e-12

report=dict(scope='Scalar recoil ladder, PINEM, Gaussian and ring identities; floating-point checks, not interval arithmetic or experimental data.',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,precision_digits=mp.mp.dps,M=M,tests='PASS',num_recoil_cases=len(rows),max_energy_residual_in_g=max(abs(r['energy_residual_in_g']) for r in rows),analytic_truncation_norm_bound=boundary_bound(M,x),pinem=pin,poisson_single_photon_max=float(one[idx]),selected=[r for r in rows if r['K_eV']==100 and r['g_over_delta'] in [.002,.01,.05,.1]])
(ROOT/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
# Publication-style figures; no measurement claim.
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':150})
fig,ax=plt.subplots(figsize=(6.2,3.1)); ns=np.arange(-13,14)
for r in [.5,1.5,3.]: ax.plot(ns,jv(ns,2*r)**2,'o-',ms=3,label=fr'$|\beta|={r}$')
ax.set(xlabel='Electron sideband index',ylabel='Probability',xticks=np.arange(-12,13,3));ax.legend();fig.tight_layout();fig.savefig(ROOT/'pinem.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.2,3.3));
for K in [100,1000,10000,200000]:
    rr=[r for r in rows if r['K_eV']==K];ax.loglog([r['g_over_delta'] for r in rr],[max(1-r['P1'],1e-16) for r in rr],'o-',ms=3,label=f'{K:g} eV')
ax.set(xlabel=r'$g_E/\Delta_2$',ylabel=r'Emission error $1-P_1$');ax.legend(ncol=2);fig.tight_layout();fig.savefig(ROOT/'recoil.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.2,3.1));ax.plot(lam,one,label=r'$\lambda e^{-\lambda}$');ax.axhline(1/math.e,ls='--',label=r'$1/e$');ax.set(xlabel=r'$\lambda=|\zeta|^2$',ylabel='Single-photon probability',xlim=(0,7),ylim=(0,.42));ax.legend();fig.tight_layout();fig.savefig(ROOT/'poisson.pdf');plt.close(fig)
print(json.dumps(report,indent=2))
