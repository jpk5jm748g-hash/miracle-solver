"""R02 independent mathematical certificates and synthetic diagnostics.
Run: OPENBLAS_NUM_THREADS=1 python verify_r02.py
SciPy proposes points; interval arithmetic, not solver termination, certifies bounds.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import minimize, root
from mpmath import iv
import mpmath
iv.dps=50
Q=iv.mpf(199)/200; D=iv.mpf(9)/10; P=iv.pi/2
q=.995; d=.9; p0=np.pi/2
DEN=10**15

def calc(x):
    n=len(x); z=np.tan(x); u=-2*np.log(np.cos(x))
    tail=np.exp(np.r_[np.cumsum(u[::-1])[::-1][1:],0]); w=q**(np.arange(n)-n)/d
    terms=w*z*z*tail
    return terms.sum(),2*z*(np.cumsum(terms)+w*tail),d*q**n*np.exp(-u.sum())

def propose(n):
    r=minimize(lambda x:calc(x)[:2],np.full(n,p0/n),jac=True,method='SLSQP',
        bounds=[(0,p0-.01)]*n,constraints=[{'type':'eq','fun':lambda x:np.sum(x)-p0,'jac':lambda x:np.ones(n)}],
        options={'ftol':1e-14,'maxiter':500})
    x=r.x
    if n==112:
        # Refine the stationary conditions; validity is independent of root status.
        def equations(v):
            _,g,_=calc(v[:-1]); return np.r_[g-v[-1],v[:-1].sum()-p0]
        rr=root(equations,np.r_[x,calc(x)[1].mean()],tol=1e-12)
        if np.linalg.norm(equations(rr.x),np.inf)<np.linalg.norm(equations(np.r_[x,calc(x)[1].mean()]),np.inf): x=rr.x[:-1]
    z=np.rint(x/p0*DEN).astype(np.int64); z[-1]+=DEN-int(z.sum())
    assert z.min()>0 and int(z.sum())==DEN
    return z.tolist()

def interval_certificate(z):
    n=len(z); x=[P*int(j)/DEN for j in z]; t=[iv.tan(j) for j in x]
    # sec^2 factors, tail excluding current coordinate
    tail=[iv.mpf(1)]*n; prod=iv.mpf(1)
    for j in range(n-1,-1,-1):
        tail[j]=prod; prod*=1+t[j]**2
    assert iv.ln(prod).b<iv.mpf(1)/2
    wt=[Q**(j-n)/D*tail[j] for j in range(n)]
    f=iv.mpf(0); g=[]
    for j in range(n):
        f+=wt[j]*t[j]**2
        g.append(2*t[j]*(f+wt[j]))
    # Use outward lower endpoint of the smallest derivative, not floating minimum.
    m=min(v.a for v in g)
    lb=(f+P*m-sum((a*b for a,b in zip(g,x)),iv.mpf(0))).a
    S=D*Q**n/prod
    return f,lb,S

def main():
    # R01 exact feasibility cutoff plus Jensen for 113..117.
    assert (D*Q**118).b<iv.mpf(1)/2
    for n in range(113,118): assert (D*Q**n*iv.cos(P/n)**(2*n)).b<iv.mpf(1)/2
    assert iv.ln(2*D*Q**18).b<iv.mpf(1)/2
    low_small=((iv.cos(P/17)**(-34)-1)/D).a
    zs={}; rows={}
    for n in range(18,113):
        z=propose(n); f,lb,S=interval_certificate(z); zs[str(n)]=z; rows[n]=(f,lb,S)
    f,lb,S=rows[112]; assert S.a>iv.mpf(1)/2
    other=min([low_small]+[r[1] for n,r in rows.items() if n!=112]); assert other>f.b
    # A certified (not merely numerical) width for the global objective.
    width=(f.b-lb).b; assert width<iv.mpf('2e-13')
    A=f*S
    eqF,_,eqS=interval_certificate([DEN//112]*111+[DEN-111*(DEN//112)])
    # Uniform ideal formula independently.
    rr=Q*iv.cos(P/112)**2
    eqA=iv.sin(P/112)**2*(1-rr**112)/(1-rr); eqS=D*rr**112; eqF=eqA/eqS
    assert f.b<eqF.a
    out={'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mpmath.__version__},
      'optimum_N':112,'candidate_cost_interval':str(f),'global_lower':str(lb),'global_gap_upper':str(width),
      'competitor_gap_lower':str((other-f.b).a),'registered_success_interval':str(S),'absorption_interval':str(A),
      'relative_cost_reduction_interval':str(1-f/eqF),'small_N_lower':str(low_small),
      'candidate_first_last_angles_rad':[float(p0*zs['112'][0]/DEN),float(p0*zs['112'][-1]/DEN)]}
    # Classical comparator: all static passive linear coherent-state networks, at M=1.
    q2=iv.mpf(99999)/100000; d2=iv.mpf(9999)/10000; n2=100
    s0=d2*q2**n2; e1=(1-s0)/2
    ep=(1-iv.sqrt(1-iv.exp(-4)))/2
    r=q2*iv.cos(P/n2)**2; a2=iv.sin(P/n2)**2*(1-r**n2)/(1-r)
    assert e1.b<ep.a
    out.update({'quantum_error_interval':str(e1),'all_passive_positive_P_error_lower':str(ep.a),'quantum_opaque_absorption_interval':str(a2)})
    # Exact singular-value lower bound for piecewise constant 4^3 voxel Maxwell Born sampling.
    n=4; m=n**3; k=iv.mpf(3); V=iv.mpf(m); diam=n*iv.sqrt(3)
    B=1+k**3*diam**3/9+3*k**2*diam**2/4
    sigma=iv.sqrt(m)*(2/iv.pi)**3
    # explicit conservative local contrast radius: Br<1/2, remainder Lipschitz <= sigma/2.
    rho=sigma/(16*iv.sqrt(m)*V*B)
    C=iv.sqrt(m)*V*B*rho*(1/(1-B*rho)+1/(1-B*rho)**2)
    born_rel=iv.sqrt(m)*V*B*rho/((1-B*rho)*sigma); assert born_rel.b<iv.mpf('0.06252')
    assert (B*rho).b<iv.mpf(1)/2 and C.b<sigma.a/2
    x=np.array(list(np.ndindex(n,n,n)),float)+.5
    j=np.array(list(np.ndindex(n,n,n)),float)-2
    freqs=2*np.pi*j/n
    M=np.exp(1j*freqs@x.T)*np.prod(np.sinc(j/n),axis=1)[:,None]
    sv=np.linalg.svd(M,compute_uv=False)
    assert abs(sv[-1]-float(sigma.mid))<1e-12
    rng=np.random.default_rng(20261130); c=(rng.random(m)+1j*rng.random(m))*float(rho.mid)/(2*np.sqrt(m))
    y=M@c; cr=np.linalg.solve(M,y)
    out.update({'maxwell_B_upper':str(B.b),'born_sigma_lower':str(sigma.a),'contrast_radius_interval':str(rho),'nonlinear_lipschitz_interval':str(C),'born_fullwave_relative_error_bound':str(born_rel.b),'born_synthetic_relative_error':float(np.linalg.norm(cr-c)/np.linalg.norm(c))})
    # Local information allocation with illustrative eta,p and equal weighted variance.
    eta=.5; p=.5; s=1-p+p*eta
    u=p/(eta*(1-eta)); v=p/((1-eta)*s); w=4*p*eta*(1-p)/s
    frac=min(1,u/(u-v+math.sqrt((u-v)*w)))
    out['local_fisher_design']={'eta':eta,'p':p,'u':u,'v':v,'w':w,'phase_setting_fraction':frac,'phase_per_launch_optimal_p':1/(1+math.sqrt(eta))}
    Path('r02_results.json').write_text(json.dumps(out,indent=2)+'\n'); Path('r02_angle_certificates.json').write_text(json.dumps({'denominator':DEN,'numerators':zs},separators=(',',':'))+'\n')
    print(json.dumps(out,indent=2)); print('PASS: interval certificate, all 95 candidate points and independent Born matrix check')
if __name__=='__main__': main()
