"""FQE V10: exact rational certificates and independent finite diagnostics.
No specialist solver, experimental input or interval certification of floating-point tests.
"""
from fractions import Fraction as F
import json, math, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import quad, solve_ivp
from scipy.constants import e, epsilon_0, c, m_e, hbar
from scipy.optimize import brentq

out={"environment":{"python":sys.version,"platform":platform.platform(),"numpy":np.__version__,"scipy":scipy.__version__},"qfi_exact_certificates":[],"qfi_small_exact_checks":[],"retry_exact":[],"port_diagnostics":[],"spinor_diagnostics":[],"delay_diagnostics":[]}
eta=F(19,20); q=1-eta; D=F(462736688,10**9); upper=4*eta/q**2*D
for den in (100,1000,10000,100000):
    p=F(1,den); mu=(1-p)/p; M=40*den; t=M+1
    # (1-p)^den <= exp(-1) < 3/8, by the exponential series.
    tail=F(3,8)**40*(t*t+2*t*mu+mu+2*mu*mu)
    risk=eta*mu/(q+eta*p)
    ratio=(risk-tail)*q/(eta*mu)
    # Truncation probability >=1-(3/8)^40; truncated mean >= mu-E[K;tail].
    mean_lower=mu-F(3,8)**40*(t+mu)
    assert 0<ratio<1 and q*mean_lower>D
    out['qfi_exact_certificates'].append(dict(p=str(p),uses=M,ratio_fraction=str(ratio),ratio=float(ratio),qfi_lower=float(ratio*upper),qfi_upper=float(upper),batch_mean_dose_lower=float(q*mean_lower)))
# exact finite joint law for small truncated priors, independent verification of posterior variance formula
for M in (4,8,16,32):
    p=F(1,4); weights=[p*(1-p)**k for k in range(M+1)]; Z=sum(weights); weights=[w/Z for w in weights]; mu=sum(k*w for k,w in enumerate(weights)); R=F(0)
    for l in range(M+1):
        row=[weights[k]*math.comb(k,l)*q**l*eta**(k-l) for k in range(l,M+1)]
        s=sum(row); first=sum(k*w for k,w in zip(range(l,M+1),row)); second=sum(k*k*w for k,w in zip(range(l,M+1),row)); R+=second-first*first/s
    assert 4*R<=4*eta*mu/q
    out['qfi_small_exact_checks'].append(dict(uses=M,QFI=float(4*R),dose=float(q*mu),ratio=float(R*q/(eta*mu))))
# Stopped repeat-until-success instrument. Use exact one-stage fractions; logs for display.
N=50000; s=F(99,100); f=F(1,10**8); r=1-s-f
for m in (1,2,3,4,6,8):
    P=s*(1-r**m)/(s+f); A=(1-r**m)/(s+f)
    # lower bound via union bound, exact arithmetic
    lower=max(F(0),1-N*(1-P)); assert 0<P<1 and A>=1
    out['retry_exact'].append(dict(cap=m,stage_success_fraction=str(P),stage_success=float(P),completion=math.exp(N*math.log1p(-float(1-P))),completion_union_lower=float(lower),attempts_per_reached_stage=float(A),expected_attempts=float(A)*(-math.expm1(N*math.log1p(-float(1-P))))/float(1-P)))
# Finite-bandwidth passive port: compare actual extraction and ideal temporal-mode projection.
for kappa in (1.,):
  for gamma in (0.,5e-7):
    T=10/(kappa+gamma)
    for G in (10.,100.,1000.,10000.):
      J=math.sqrt(kappa*G)/2
      mat=np.array([[-gamma/2,-J],[J,-G/2]]) # b transformed by a constant phase
      init=np.array([1.,0.]); Rm=kappa/(kappa+gamma)*(-math.expm1(-(kappa+gamma)*T))
      amp=lambda t: expm(mat*t)@init
      a,b=amp(T); intr=quad(lambda t: gamma*amp(t)[0]**2,0,T,epsabs=1e-12)[0]
      R=quad(lambda t:G*amp(t)[1]**2,0,T,epsabs=1e-10)[0]
      # resolve narrow fast transient with breakpoints
      grid=sorted(set([0.,T]+[x/G for x in (1,2,5,10,20,50) if x/G<T]))
      overlap=sum(quad(lambda t:math.sqrt(kappa*G)*math.exp(-(kappa+gamma)*t/2)*amp(t)[1],lo,hi,epsabs=1e-12)[0] for lo,hi in zip(grid,grid[1:]))/math.sqrt(Rm)
      R=sum(quad(lambda t:G*amp(t)[1]**2,lo,hi,epsabs=1e-12)[0] for lo,hi in zip(grid,grid[1:]))
      err=(5+4*gamma*T)*kappa/G
      l2=math.sqrt(kappa)*((gamma+3*kappa)/G*math.sqrt(T)+1/math.sqrt(G))
      low=max(0,math.sqrt(Rm)-l2)**2
      residual=abs(1-a*a-b*b-intr-R)
      assert residual<1e-9 and abs(R-Rm)<=err+1e-10 and overlap**2>=low-1e-10
      out['port_diagnostics'].append(dict(Gamma_over_kappa=G,gamma_over_kappa=gamma,release=R,markov=Rm,mode_probability=overlap**2,mode_lower=low,energy_residual=residual,probability_error_bound=err))
# Free collinear positive-energy spinor frames (units mc=1, vertex rate scale=1).
I=np.eye(2); sz=np.diag([1.,-1.]); ax=np.block([[np.zeros((2,2)),np.array([[0,1],[1,0]])],[np.array([[0,1],[1,0]]),np.zeros((2,2))]])
az=np.block([[np.zeros((2,2)),sz],[sz,np.zeros((2,2))]])
def U(p):
    t=math.atan(p)/2; return np.vstack((math.cos(t)*I,math.sin(t)*sz))
for p0 in (-2.,0.,.45,2.):
  for shift in (-.2,.0001,.05):
    p=p0+shift; Q=.1; vertex=lambda z:U(z-Q).T@(az+.2j*ax)@U(z)
    err=np.linalg.norm(vertex(p)-vertex(p0),2); bound=1.2*abs(shift)
    assert err<=bound+1e-14
    out['spinor_diagnostics'].append(dict(p=p,p0=p0,error=err,bound=bound))
# Sommerfeld-Page dimensionless delay tau=1, physical mass=1. Verify root and causal energy identity.
for ratio in (.25,.5,.9,1.1,2.):
    # ratio = C*tau/m; m_b=1-ratio
    C=ratio; mb=1-ratio
    char=lambda x:mb*x-C*math.expm1(-x)
    if ratio>1:
        hi=2.
        while char(hi)>0: hi*=2
        root=brentq(char,1e-7,hi)
        assert root>0 and abs(char(root))<1e-9
        out['delay_diagnostics'].append(dict(Ctau_over_m=ratio,positive_root=root,residual=abs(char(root))))
    else:
        # method of steps with constant zero past and smooth compact drive on [0,1].
        force=lambda t:math.sin(math.pi*t)**2 if 0<=t<=1 else 0.
        sols=[]; vprev=0.; W=0.; loss=0.
        for k in range(8):
            prev=lambda t: 0. if k==0 else float(sols[k-1].sol(t-1)[0])
            def rhs(t,y):
                v=y[0]; past=prev(t); F0=force(t)
                return [(F0+C*(past-v))/mb,F0*v,C/2*(v-past)**2]
            sol=solve_ivp(rhs,(k,k+1),[vprev,W,loss],dense_output=True,rtol=2e-11,atol=2e-13)
            assert sol.success; sols.append(sol); vprev,W,loss=sol.y[:,-1]
        hist=quad(lambda t:sols[-1].sol(t)[0]**2,7,8,epsabs=1e-11)[0]
        E=.5*mb*vprev**2+.5*C*hist; residual=abs(W-loss-E)
        assert residual<2e-9
        out['delay_diagnostics'].append(dict(Ctau_over_m=ratio,energy=E,work=W,dissipated=loss,residual=residual))
# Nominal physical radius scale; this is a classical shell threshold, not measured electron size.
out['classical_radius_threshold_m']=e**2/(6*math.pi*epsilon_0*m_e*c*c)
# Kinematic telescope: 50 keV initial energy, 1 eV quanta, ending rest. Units eV and eV/c.
K=50000.; mc2=m_e*c*c/e; p=lambda K: math.sqrt(K*(K+2*mc2)); momenta=[p(K-i) for i in range(N+1)]; Qs=[momenta[i]-momenta[i+1] for i in range(N)]; assert min(Qs)>0
out['cascade_kinematics']={'initial_p_eV_over_c':p(K),'first_Q_eV_over_c':Qs[0],'last_Q_eV_over_c':Qs[-1],'telescope_residual_eV_over_c':abs(math.fsum(Qs)-p(K))}
out['status']='PASS (exact rational certificates and floating-point diagnostics as labeled; not a formal or full-wave solve)'
Path(__file__).with_name('verification_v10.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
