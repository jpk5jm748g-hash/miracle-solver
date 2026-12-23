#!/usr/bin/env python3
"""R03 reproducible verification. Exact integer/rational checks and separate float tests.
Run from archive root: python code/r03_verify.py
"""
import json, math, platform, sys
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import comb, factorial
import numpy as np
import scipy
from scipy.special import eval_genlaguerre, roots_hermitenorm, ndtr
from scipy.integrate import quad
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'; G=ROOT/'figures'; D.mkdir(exist_ok=True); G.mkdir(exist_ok=True)
results={'environment':{'python':sys.version.split()[0], 'numpy':np.__version__, 'scipy':scipy.__version__, 'matplotlib':matplotlib.__version__, 'platform':platform.platform()}}

def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def sff_poly(n):
    # A_N(x) = sum_{m,k<n} min!/max! * x^|m-k| (L_min^|m-k|(x))^2
    A=[F(0)]*(2*n-1)
    for m in range(n):
        for k in range(m,n):
            d=k-m
            L=[F((-1)**j*comb(m+d,m-j),factorial(j)) for j in range(m+1)]
            w=F(factorial(m),factorial(k))*(1 if m==k else 2)
            for j,v in enumerate(mul(L,L)): A[d+j]+=w*v
    return A

polys=[]
for n in range(1,25):
    A=sff_poly(n)
    assert A[0]==n and (A[1] if len(A)>1 else 0)==0
    # K_conn(t)=N - exp(-x) A(x), x=t^2. First-order coefficient is N.
    polys.append({'N':n,'degree':len(A)-1,'A0':str(A[0]),'A1':str(A[1] if len(A)>1 else 0),'coefficients':[str(v) for v in A]})
results['exact_GUE_polynomial_checks']={'sizes':24,'constant_term_and_first_derivative':'PASS'}
(D/'r03_gue_polynomials.json').write_text(json.dumps(polys,indent=2)+'\n')

def form_matrix(n,t):
    x=t*t; B=np.zeros((n,n),complex)
    for m in range(n):
        for k in range(m,n):
            d=k-m; val=np.exp(-x/2)*math.sqrt(factorial(m)/factorial(k))*(1j*t)**d*eval_genlaguerre(m,d,x)
            B[m,k]=B[k,m]=val
    return B

def sff(n,t):
    B=form_matrix(n,t)
    return n-np.sum(np.abs(B)**2),abs(np.trace(B))**2

# Independent Gaussian quadrature of the Hermite functions (not an interval certificate).
x,w=roots_hermitenorm(240); w=w/math.sqrt(2*math.pi)
quaderr=0.; sferr=0.; cases=0
for n in (1,2,4,8,12):
    P=np.empty((n,len(x))); P[0]=1
    if n>1: P[1]=x
    for m in range(1,n-1): P[m+1]=(x*P[m]-math.sqrt(m)*P[m-1])/math.sqrt(m+1)
    for t in (0.,.125,.5,1.,2.,3.,4.):
        B=(P*(w*np.exp(1j*t*x)))@P.T
        A=form_matrix(n,t)
        quaderr=max(quaderr,float(np.max(np.abs(B-A))))
        sferr=max(sferr,abs(float(np.sum(abs(B)**2)-np.sum(abs(A)**2))))
        cases+=1
assert quaderr<1e-11 and sferr<1e-10
results['float_GUE_quadrature']={'cases':cases,'nodes':240,'max_matrix_entry_abs_error':quaderr,'max_connected_sff_abs_error':sferr}

# Finite-window sine-process form factor versus its exact triangular limit.
win=[]
for L in (2,4,8,16,32):
    bnd=(1+2*(1+math.log(L))/math.pi**2)/L
    maxerr=0.
    for t in np.linspace(0,2,81):
        val=1-2*quad(lambda s:(1-s/L)*np.sinc(s)**2*np.cos(2*math.pi*t*s),0,L,epsabs=1e-10,limit=500)[0]
        maxerr=max(maxerr,abs(val-min(abs(t),1)))
    assert maxerr<=bnd+1e-9
    win.append({'L':L,'grid_points':81,'max_observed_error':maxerr,'analytic_uniform_bound':bnd})
results['sine_window_float']=win

# Full support dynamics on a finite unwrapped interval, exact integer gate weights.
lo,hi=-8,7; n=hi-lo+1; state={1<<(-lo):1}; den=1; fronts=[]; totalstates=0
for layer in range(7):
    for i in range(lo,hi):
        if (i-layer)%2: continue
        a,b=1<<(i-lo),1<<(i+1-lo); mask=a|b
        new=defaultdict(int)
        for s,c in state.items():
            if s&mask:
                base=s&~mask
                for z,u in ((a,1),(b,1),(mask,3)): new[base|z]+=u*c
            else: new[s]+=5*c
        state=dict(new); den*=5
    t=layer+1
    assert sum(state.values())==den and 0 not in state
    real=defaultdict(int)
    for s,v in state.items(): real[s.bit_length()-1+lo]+=v
    # initial right end x=0, first edge outward: R_t=1-t+2Bin(t-1,4/5)+Bern(4/5)
    pred=defaultdict(int)
    for b in range(t):
        for e,w0 in ((0,1),(1,4)):
            pred[1-t+2*b+e]+=comb(t-1,b)*4**b*w0
    assert {x:F(v,den) for x,v in real.items()}=={x:F(v,5**t) for x,v in pred.items()}
    totalstates+=len(state)
    fronts.append({'layers':t,'nonzero_support_states':len(state),'probability_sum':'1','endpoint_distribution':{str(k):str(F(v,den)) for k,v in sorted(real.items())}})
results['exact_brickwork']={'layers':7,'support_states_summed':totalstates,'checks':fronts}

# Noncommuting embedded-state Hamiltonian: exact sparse integer matrix entries
# by computational-basis action; then independent float diagonalization in translation-zero sector.
scar=[]
for n in (4,6,8,10):
    d=1<<n; H=np.zeros((d,d),dtype=np.int64); zsum=np.empty(d,dtype=np.int64)
    for s in range(d):
        zsum[s]=n-2*s.bit_count()
        for i in range(n):
            j=(i+1)%n
            if s>>i&1:
                H[s^(1<<j),s]+=1
                H[s,s]+=1-2*(s>>j&1)
    assert np.array_equal(H,H.T) and not H[:,0].any() and np.trace(H)==0
    # Exact trace variance: each h_j has tau(h_j^2)=1; pair covariances zero.
    assert int(np.sum(H*H))==n*d
    orbits=[]; seen=set()
    for s in range(d):
        if s in seen: continue
        orbit=[]; a=s
        while a not in orbit:
            orbit.append(a);a=((a<<1)&(d-1))|(a>>(n-1))
        seen.update(orbit); orbits.append(orbit)
    B=np.zeros((d,len(orbits)))
    for j,o in enumerate(orbits): B[o,j]=1/math.sqrt(len(o))
    Hb=B.T@H@B; e,V=eigh(Hb)
    residual=float(np.linalg.norm(H@B-B@Hb,'fro')/max(1,np.linalg.norm(H@B,'fro')))
    assert residual<1e-12
    diag=(abs(B@V)**2).T@(zsum/n)
    keep=abs(e)<=n**.75
    assert keep.any()
    scar.append({'N':n,'dimension':d,'momentum_zero_dimension':len(orbits),'exact_normalized_trace_H2':n,'shell_dimension':int(keep.sum()),'shell_mean_Z':float(diag[keep].mean()),'scar_Z':1,'sector_invariance_residual':residual})
results['embedded_state']=scar

# Commuting l-bit exact OTOC checked independently by direct matrix evolution.
lbit=[]; maxerr=0.
for n in (5,7):
    d=1<<n; s=np.arange(d); z=np.array([1-2*((s>>i)&1) for i in range(n)])
    J=lambda i,j: 0.7*np.exp(-abs(i-j)/1.3)
    E=sum((.11+.07*i)*z[i] for i in range(n)) + sum(J(i,j)*z[i]*z[j] for i in range(n) for j in range(i+1,n))
    X0=np.eye(d)[s^1,:]
    for t in (.1,1.,4.,13.,50.):
        u=np.exp(1j*t*E); A=u[:,None]*X0*u.conj()[None,:]
        for j in range(1,n):
            Xj=np.eye(d)[s^(1<<j),:]; C=A@Xj-Xj@A
            val=float(np.vdot(C,C).real/d); target=4*np.sin(2*J(0,j)*t)**2
            err=abs(val-target);maxerr=max(maxerr,err)
            lbit.append({'n':n,'site':j,'t':t,'commutator_squared':val,'formula':float(target),'abs_error':err})
assert maxerr<1e-10
results['lbit_float']={'cases':len(lbit),'max_abs_error':maxerr}
(D/'r03_lbit.json').write_text(json.dumps(lbit,indent=2)+'\n')

# Figures are analytic-reference curves or floating evaluation of exact formulas.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
fig,ax=plt.subplots(figsize=(6.1,3.5))
for n in (4,8,16,32):
    ts=np.linspace(0,4,200); ax.plot(ts,[sff(n,t*math.sqrt(n))[0]/n for t in ts],label=f'N = {n}')
ax.set(xlabel=r'$t/\sqrt{N}$ (Gaussian weight $e^{-x^2/2}$)',ylabel=r'$K_{\rm conn}(t)/N$',ylim=(-.02,1.04));ax.legend(frameon=False,ncol=2);fig.tight_layout();fig.savefig(G/'r03_gue.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.5))
for t in (10,40,160):
    a=1; lo1=1-t; hi1=1+t; r=np.arange(lo1,hi1+1)
    probs=np.zeros(len(r));
    for b in range(t):
        p=comb(t-1,b)*(.8**b)*(.2**(t-1-b))
        for e,w0 in ((0,.2),(1,.8)): probs[1-t+2*b+e-lo1]+=p*w0
    f=.25*(1+3*np.cumsum(probs)); ax.step((r-.6*t)/math.sqrt(t),f,where='post',label=f'{t} layers')
s=np.linspace(-3,3,250);ax.plot(s,.25*(1+3*ndtr(s/.8)),'k--',label='Gaussian limit');ax.set(xlabel=r'$(L-0.6t)/\sqrt{t}$',ylabel='Mean optimal entanglement fidelity',ylim=(.23,1.02));ax.legend(frameon=False);fig.tight_layout();fig.savefig(G/'r03_front.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.1,3.5));t=np.logspace(-1,5,250); J0=.7; xi=1.3
for r in (1,4,8,12):
    x=4*J0*np.exp(-r/xi)*t
    ax.semilogx(t,2-2*np.sinc(x/np.pi),label=f'r = {r}')
ax.axhline(1,color='k',ls=':',lw=.9);ax.set(xlabel=r'$T$ ($\hbar=1$)',ylabel='Time-averaged squared commutator');ax.legend(frameon=False,ncol=2);fig.tight_layout();fig.savefig(G/'r03_lbit.pdf');plt.close(fig)
(D/'r03_results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps({k:v for k,v in results.items() if k!='exact_brickwork'},indent=2));print('Exact brickwork:',totalstates,'summed nonzero supports, all 7 full endpoint laws PASS')
