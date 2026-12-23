#!/usr/bin/env python3
"""R5 local verification. Fractions are exact; all numerical comparisons are floating checks."""
from fractions import Fraction as Q
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
out={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'scope':'Synthetic models; Fraction bounds exact; floating comparisons not interval certificates.'}
# Gate time = 1, gamma*T=1e-4, chi*T=pi/2. Guard includes readout and rotation.
mu=Q(85849); gamma=Q(1,10000); nb=Q(1,100000); eta=Q(99999,100000)
T=Q(1); L=Q(1,100000); delta=Q(1,10000000); tf=T+L
d=gamma*(1+nb); u=gamma*nb; s=d+u
assert 0<s*tf<1
n0upper=mu/(1-s*tf)
# Good event: no upward jump, no missed gate loss, no guard jumps.
loss_upper=u*tf+n0upper*((u+(1-eta)*d)*T+s*L)
count_upper=eta*d*n0upper*T
# pi^2 < 10; chi*T=pi/2; F >= (1-loss_upper)*(1-timing_upper).
timing_upper=10*mu*delta**2/T**2*(count_upper**2+count_upper)
assert loss_upper<1 and timing_upper<1
lower=(1-loss_upper)*(1-timing_upper)
assert lower>Q(9997,10000)
# Exact number overhead bound for precompensated coherent preparation.
overhead_upper=1/(1-s*tf)
mu_f=float(mu); sf=float(s); tf_f=float(tf); df=float(d); uf=float(u); ef=float(eta)
n0=mu_f*math.exp(sf*tf_f)
lam=ef*df*n0*(-math.expm1(-sf*float(T)))/sf
p=math.exp(-uf*tf_f-n0*(-math.expm1(-sf*tf_f)-ef*df*(-math.expm1(-sf*float(T)))/sf))
out['thermal_gate']={'mu':int(mu),'gammaT':float(gamma),'nbar':float(nb),'eta':float(eta),'guard_over_T':float(L),'jitter_over_T':float(delta),'rotation_rate_times_T_min_for_guard_half':2*math.pi/float(L),'exact_fidelity_lower_fraction':str(lower),'exact_fidelity_lower_float_display':float(lower),'exact_good_event_loss_upper_fraction':str(loss_upper),'exact_timing_error_upper_fraction':str(timing_upper),'good_event_probability_float':p,'conditional_gate_detected_mean_float':lam,'initial_mean_float':n0,'exact_preparation_overhead_upper_fraction':str(overhead_upper)}
# Independently verify killed population propagator for moderate parameters (truncated; tail tiny).
N=100; m=3.; gam=.2; nth=.3; down=gam*(1+nth); up=gam*nth; rate=down+up; gate=.8; guard=.15; eff=.85; end=gate+guard
initial=np.array([math.exp(-m)*m**n/math.factorial(n) for n in range(N)])
base=np.diag([-rate*n-up for n in range(N)])
G=base.copy()
for n in range(1,N): G[n-1,n]=eff*down*n
kill=expm(base*guard)@expm(G*gate)@initial
expected=math.exp(-up*end+m*(math.exp(-rate*end)+eff*down/rate*(-math.expm1(-rate*gate))-1))
assert abs(kill.sum()-expected)<1e-12
cond=kill/kill.sum(); expected_n=m*math.exp(-rate*end)
assert abs(np.arange(N)@cond-expected_n)<1e-12
# All-record moment evolution, independent matrix exponential.
Lmat=base.copy()
for n in range(1,N): Lmat[n-1,n]=down*n
for n in range(N-1): Lmat[n+1,n]=up*(n+1)
full=expm(Lmat*end)@initial
r=math.exp(-gam*end); nmean=nth+(m-nth)*r
fac2=r*r*m*m+4*up*(nth*(1-r*r)/(2*gam)+(m-nth)*(r-r*r)/gam)
assert abs(np.arange(N)@full-nmean)<1e-11
assert abs((np.arange(N)*(np.arange(N)-1))@full-fac2)<1e-10
out['thermal_gate']['population_check']={'cutoff':N,'good_probability_matrix':float(kill.sum()),'good_probability_formula':expected,'conditional_mean_error':float(abs(np.arange(N)@cond-expected_n)),'all_record_mean_error':float(abs(np.arange(N)@full-nmean)),'factorial_moment_error':float(abs((np.arange(N)*(np.arange(N)-1))@full-fac2))}
# Joint force/cost: exact polynomial integration on half interval, symmetry.
a,b=Q(3,26),Q(9,26); lamj=(b*b-a*a)/4; nu=(a*a+b*b)/4
# u(y)=-1, (y^2/2-nu)/lambda, +1 on y>=0; reflect evenly.
segments=[(Q(0),a,[Q(-1)]),(a,b,[-nu/lamj,Q(0),1/(2*lamj)]),(b,Q(1,2),[Q(1)])]
def integ(poly,l,h):return sum(c*(h**(j+1)-l**(j+1))/Q(j+1) for j,c in enumerate(poly))
def mul(p,q):
    v=[Q(0)]*(len(p)+len(q)-1)
    for i,c in enumerate(p):
        for j,d in enumerate(q):v[i+j]+=c*d
    return v
mean=2*sum(integ(p,l,h) for l,h,p in segments); assert mean==0
B=2*sum(integ(mul(p,p),l,h) for l,h,p in segments)
S=2*sum(integ(mul(p,[Q(0),Q(0),Q(1,2)]),l,h) for l,h,p in segments)
assert 0<B<1 and 0<S<Q(1,32)
assert (a*a/2-nu)/lamj==-1 and (b*b/2-nu)/lamj==1
# Colored quasi-static phase noise q = xi*S^2; exact optimum is at Smax when 2xi*Smax^2<=1.
xi=Q(100); assert 2*xi*S*S<1
out['joint_resources']={'T':1,'A':1,'B_exact':str(B),'Smax_exact':str(S),'lambda_exact':str(lamj),'nu_exact':str(nu),'B_float':float(B),'Smax_float':float(S),'normalized_noiseless_QFI':float(S*S),'colored_xi':100,'quasistatic_normalized_QFI':float(S*S)*math.exp(-2*float(xi*S*S))}
# Exact reservoir bound: constant g=1/2, band [1,2], Omega=3/2.
# log interval for positive rational via atanh series, guaranteed geometric tail.
def log_interval(x,n=220):
    z=(x-1)/(x+1); k=abs(z); zz=z*z; v=z; ss=Q(0)
    for j in range(n):ss+=2*v/(2*j+1); v*=zz
    tail=2*k**(2*n+1)/(Q(2*n+1)*(1-k*k))
    return ss-tail,ss+tail
def f_interval(E):
    l,h=log_interval((E-1)/(E-2)); return E-Q(3,2)-h/4,E-Q(3,2)-l/4
lo,hi=Q(899,1000),Q(901,1000)
assert f_interval(lo)[1]<0<f_interval(hi)[0]
w=1/(1+Q(1,4)/((1-hi)*(2-hi))); mean_lower=2*w*w
assert mean_lower>Q(18,100)
root=brentq(lambda x:x-1.5-.25*math.log((x-1)/(x-2)),float(lo),float(hi))
weight=1/(1+.25/((1-root)*(2-root)))
out['continuum_reservoir']={'band':[1,2],'system_frequency':1.5,'coupling':.5,'lower_root_exact_bracket':[str(lo),str(hi)],'upper_root_exact_bracket':[str(3-hi),str(3-lo)],'lower_root_float':root,'weight_float':weight,'weight_lower_exact':str(w),'time_averaged_survival_lower_exact':str(mean_lower),'time_averaged_survival_lower_float_display':float(mean_lower)}
# Nonlinear spatial continuum benchmark: manufactured smooth solution on a periodic axis;
# equivalent to the transverse-constant sector of the 3-torus with normalized volume.
errs=[]; hs=[]
for N in [16,32,64,128]:
    h=2*math.pi/N; x=np.arange(N)*h; C=np.cos(x)
    # U=cos(t)*cos(x); equation U_tt - U_xx + U + U^3 = U + U^3.
    def rhs(t,y):
        v,w=y[:N],y[N:]; U=math.cos(t)*C
        lap=(np.roll(v,1)+np.roll(v,-1)-2*v)/h**2
        return np.r_[w,lap-v-v**3+U+U**3]
    sol=solve_ivp(rhs,(0,1),np.r_[C,np.zeros(N)],rtol=2e-11,atol=2e-12,method='DOP853'); assert sol.success
    e=sol.y[:N,-1]-math.cos(1)*C; err=np.sqrt(np.mean(e**2)); errs.append(float(err)); hs.append(h)
rates=[math.log(errs[i-1]/errs[i],2) for i in range(1,len(errs))]; assert min(rates)>1.9
out['nonlinear_lattice']={'grid':[16,32,64,128],'h':hs,'rms_errors':errs,'observed_orders':rates,'note':'Spatially transverse-constant forced smooth solution; floating temporal solver, not rigorous temporal error.'}
# Finite-band quartic quadrature cross-check: periodic real field with K=2 and N>4K.
coeff=np.array([.3,.4,-.2,.1,.17]);
def field(x):return coeff[0]+coeff[1]*np.cos(x)+coeff[2]*np.sin(x)+coeff[3]*np.cos(2*x)+coeff[4]*np.sin(2*x)
q9=np.mean(field(np.arange(9)*2*np.pi/9)**4); q129=np.mean(field(np.arange(129)*2*np.pi/129)**4); assert abs(q9-q129)<1e-13
out['quartic_quadrature']={'K':2,'N':9,'absolute_difference':float(abs(q9-q129))}
# Nonlinear continuum memory Lyapunov parameters m0^2=1, gamma=1, r0=1, ||b||^2=1, eps=1/4.
eps=Q(1,4); Cplus=1+eps+eps # cross estimate |<u,v>|<=E, gamma/2||u||^2<=E
Cminus=1-eps; c=min(2*(1-eps),2*(1-eps/2),eps,4*eps)
# gradient potential is weighted eps*2; using eps smaller is conservative.
assert c>0 and Cminus>0
out['memory_energy']={'epsilon':str(eps),'Etilde_over_E_lower':str(Cminus),'Etilde_over_E_upper':str(Cplus),'decay_rate_lower':str(c/Cplus),'prefactor_upper':str(Cplus/Cminus)}
# Exact binomial minimax calibration example: reject small number of bright Ramsey outcomes.
n=200; p0,p1=Q(3,4),Q(2,3)
def pmf(p):return [Q(math.comb(n,k))*p**k*(1-p)**(n-k) for k in range(n+1)]
f0,f1=pmf(p0),pmf(p1); assert sum(f0)==sum(f1)==1
alpha=Q(0); beta=Q(1)
for k in range(n+1):
    theta=(beta-alpha)/(f0[k]+f1[k])
    if 0<=theta<=1:
        risk=alpha+theta*f0[k]
        assert risk==beta-theta*f1[k]
        break
    alpha+=f0[k]; beta-=f1[k]
else: raise AssertionError('No equalizer')
out['collapse_test']={'n':n,'p0_exact':str(p0),'p1_exact':str(p1),'threshold_k':k,'randomize_at_k':float(theta),'minimax_risk_float_display':float(risk),'theta_exact':str(theta),'risk_exact':str(risk)}
# Figures: analytic good-event bound vs bath occupation; exact joint acceleration; convergence.
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.figsize':(6.2,3.3)})
ns=np.logspace(-7,-1,240); ss=float(gamma)*(1+2*ns); dd=float(gamma)*(1+ns); uu=float(gamma)*ns
nn=mu_f*np.exp(ss*tf_f)
ps=np.exp(-uu*tf_f-nn*(-np.expm1(-ss*tf_f)-ef*dd*(-np.expm1(-ss))/ss))
fig,ax=plt.subplots(); ax.loglog(ns,1-ps); ax.set(xlabel='Bath occupation',ylabel='Probability of an excluded record',title='Thermal and guard-time failure probability'); fig.tight_layout(); fig.savefig(ROOT/'r5_thermal.pdf'); plt.close(fig)
y=np.linspace(-.5,.5,1001); t=y+.5; acc=np.clip((y*y/2-float(nu))/float(lamj),-1,1)
fig,ax=plt.subplots(); ax.plot(t,acc,label='Joint force/cost optimum'); ax.axhline(1,ls=':',color='gray'); ax.axhline(-1,ls=':',color='gray'); ax.set(xlabel='Normalized time',ylabel='Relative acceleration',title='Exact clipped-quadratic control'); ax.legend(); fig.tight_layout(); fig.savefig(ROOT/'r5_joint.pdf'); plt.close(fig)
fig,ax=plt.subplots(); ax.loglog(hs,errs,'o-',label='RMS error'); ax.loglog(hs,np.array(hs)**2*errs[0]/hs[0]**2,'--',label='Second-order reference'); ax.set(xlabel='Grid spacing',ylabel='RMS displacement error',title='Nonlinear continuum cross-check'); ax.legend(); fig.tight_layout(); fig.savefig(ROOT/'r5_lattice.pdf'); plt.close(fig)
(ROOT/'r5_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('PASS: exact fractions, killed population/moments, reservoir brackets, joint resource optimum, nonlinear lattice and quartic quadrature cross-checks.')
