"""R02 exact rational certificates and independent floating-point model checks.
No internet or external solver required. Run with Python 3 and numpy, scipy, sympy.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction as Q
import json, random, platform, math
import sympy as sp
import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parent

def check_moments(L,d,m,t):
    n=L.cols
    V=L[:d,:]*L[:d,:].T
    G=L[:d,:]*L[d:,:].T
    F=L[d:,:]*L[d:,:].T
    delta=t*L[:d,0]; c=t*L[d:,0]
    Vp=V.pinv(); K=F-G.T*Vp*G; z=c-G.T*Vp*delta
    assert V*Vp*delta==delta and V*Vp*G==G
    Kp=K.pinv(); assert K*Kp*z==z
    q0=(delta.T*Vp*delta+z.T*Kp*z)[0]
    assert q0==t*t
    # Explicit finite alphabet. P and Q have exact rational probabilities.
    N=2**n; gram=sp.zeros(d+m+1); mean=sp.zeros(d+m+1,1)
    sump=sumq=sp.S.Zero
    for signs in product((-1,1), repeat=n):
        y=L*sp.Matrix(signs); u=t*signs[0]
        w=sp.Rational(1,N); p=w*(1+u); q=w*(1-u)
        assert p>0 and q>0 and (p-q)/(p+q)==u
        sump+=p; sumq+=q
        v=y.col_join(sp.Matrix([u])); gram+=w*v*v.T; mean+=w*v
        # local parametric probabilities remain positive at a computable radius
        score=y[d:,:]; radius=(1-abs(t))/(1+sum(abs(x) for x in score))
        assert radius>0
    assert sump==sumq==1 and mean==sp.zeros(d+m+1,1)
    a=delta.col_join(c); expected=L*L.T
    assert gram==expected.row_join(a).col_join(a.T.row_join(sp.Matrix([[t*t]])))
    # Score family tangent is normalized by the zero score mean. Jensen equality exact.
    return q0

def rational_certificates():
    rng=random.Random(20261130); cases=0; singular=0
    for _ in range(40):
        d,m=rng.randint(1,3),rng.randint(1,3); n=d+m
        while True:
            L=sp.Matrix(n,n,lambda i,j:rng.randint(-3,3))
            if L.det()!=0: break
        t=sp.Rational(rng.randint(1,8),9)
        check_moments(L,d,m,t); cases+=1
    # Singular V, singular K, and both. Underlying signs recover contrast.
    matrices=[(sp.Matrix([[1,0],[2,0],[0,1]]),2,1),
              (sp.Matrix([[1,0],[0,1],[0,2]]),1,2),
              (sp.Matrix([[1,0],[2,0],[0,1],[0,2]]),2,2),
              (sp.Matrix([[0,0],[0,0],[1,0],[0,1]]),2,2)]
    for L,d,m in matrices:
        check_moments(L,d,m,sp.Rational(3,5)); cases+=1; singular+=1
    # Rational enclosure for f(q)=2 sum_{k>=0} q^(k+1)/(2k+1)
    q=Q(9,25); N=80
    lower=sum((2*q**(k+1)/Q(2*k+1) for k in range(N)),Q(0))
    tail=2*q**(N+1)/(Q(2*N+1)*(1-q))
    upper=lower+tail
    assert upper-lower<Q(1,10**35)
    return {'cases':cases,'singular_cases':singular,'exact_moment_residual':'0',
            'q':'9/25','entropy_lower_fraction':str(lower),'entropy_upper_fraction':str(upper),
            'entropy_enclosure_midpoint_float':float((lower+upper)/2),'entropy_enclosure_width_upper':float(tail)}

def quantum_checks():
    rng=np.random.default_rng(2468); min_slack=1.; min_block=1.; max_q_error=0.
    for _ in range(100):
        n=4
        def state():
            Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); r=Z@Z.conj().T+np.eye(n); return r/np.trace(r)
        p,q=state(),state(); w=(p+q)/2; delta=(p-q)/2
        eig,vec=np.linalg.eigh(w)
        def sld(a): return vec@(2*(vec.conj().T@a@vec)/(eig[:,None]+eig[None,:]))@vec.conj().T
        U=sld(delta); Ls=[]; As=[]
        def herm():
            Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return (Z+Z.conj().T)/2
        for _ in range(2):
            D=herm(); D-=np.trace(D).real/n*np.eye(n); Ls.append(sld(D))
        for _ in range(3): As.append(herm())
        allA=As+[U]+Ls
        def inner(a,b):
            return (np.trace(w@(a@b+b@a)).real/2-np.trace(w@a).real*np.trace(w@b).real)
        B=np.array([[inner(a,b) for b in allA] for a in allA]); qQ=B[3,3]
        def logm(r):
            e,v=np.linalg.eigh(r); return (v*np.log(e))@v.conj().T
        S=np.trace(delta@(logm(p)-logm(q))).real
        t=brentq(lambda t:2*t*np.arctanh(t)-S,0,1-1e-14)
        slack=t*t-qQ; min_slack=min(min_slack,slack); B[3,3]=t*t; min_block=min(min_block,np.linalg.eigvalsh(B)[0])
        _,uvec=np.linalg.eigh(U); pp=np.diag(uvec.conj().T@p@uvec).real; qq=np.diag(uvec.conj().T@q@uvec).real
        q_meas=np.sum((pp-qq)**2/(2*(pp+qq))); max_q_error=max(max_q_error,abs(q_meas-qQ))
    assert min_slack>-1e-10 and min_block>-1e-10 and max_q_error<1e-10
    return {'cases':100,'min_quantum_Jensen_slack':min_slack,'min_joint_block_eigenvalue':min_block,'max_SLD_measurement_residual':max_q_error}

def cycle_checks():
    ph,pc=1/(1+np.exp(.5)),1/(1+np.exp(2.)); A=1.5; d=ph-pc; b=ph+pc-2*ph*pc
    G=np.zeros((4,4)); G[1,2]=G[2,1]=1
    r0=np.diag(np.kron([1-ph,ph],[1-pc,pc])); U=expm(-.8j*G); r=U@r0@U.conj().T
    # Reorder 4 qubits (working hot,cold,bath hot,cold) by complete swaps.
    P=np.zeros((16,16))
    for i in range(16):
        bits=f'{i:04b}'; j=int(bits[2:]+bits[:2],2); P[j,i]=1
    out=P@np.kron(r,r0)@P.T; expected=np.kron(r0,r)
    err=np.linalg.norm(out-expected); assert err<1e-14
    mu=np.sin(.8)**2*d; bath_change=np.trace((r-r0)@np.diag([0.,2.,.5,2.5])).real
    assert abs(bath_change-A*mu)<1e-14
    tr=math.pi/2; g=1.; R=.02; budget=.20
    lo=math.asin(math.sqrt(R*b/(d*d*(1+R)))); hi=math.asin(math.sqrt(min(1,budget/(A*d))))
    assert lo<=hi
    xstar=brentq(lambda x:math.tan(x)-2*(x+g*tr),.1,math.pi/2-1e-8)
    xopt=min(hi,max(lo,xstar)); f=lambda x:np.sin(x)**2/(x/g+tr)
    assert np.max(f(np.linspace(lo,hi,10001)))<=f(xopt)+1e-13
    # Near-Carnot scaling with exact target average work, no physical experiment.
    scal=[]; beta_h=.5; beta_c=1.; eh=1.; T=2.; target=.1; s=.7
    for affinity in [1e-1,1e-2,1e-3,1e-4,1e-5]:
        ec=(beta_h*eh+affinity)/beta_c; pc=1/(1+math.exp(beta_c*ec)); dh=ph-pc
        w=(eh-ec)*s*dh; N=math.ceil(target*T/w); residual=target*T-(N-1)*w
        last_s=residual/((eh-ec)*dh); assert -1e-12<=last_s<=s+1e-12
        entropy_rate=affinity*target/(eh-ec)
        var=(eh-ec)**2*((N-1)*(s*(ph+pc-2*ph*pc)-(s*dh)**2)+last_s*(ph+pc-2*ph*pc)-(last_s*dh)**2)
        scal.append(dict(affinity=affinity,copies=N,power=target,entropy_rate=entropy_rate,work_variance=var,efficiency=1-ec/eh))
    return {'full_reset_frobenius_residual':err,'bath_entropy_residual':abs(bath_change-A*mu),'reset_time':tr,'optimal_phase':xopt,'feasible_phase_interval':[lo,hi],'scaling':scal}

if __name__=='__main__':
    result={'environment':{'python':platform.python_version(),'sympy':sp.__version__,'numpy':np.__version__,'scipy':scipy.__version__},'rational':rational_certificates(),'quantum':quantum_checks(),'cycle':cycle_checks()}
    (ROOT/'results_r02.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
