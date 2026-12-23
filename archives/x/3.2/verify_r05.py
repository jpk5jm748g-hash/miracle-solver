"""Independent finite-state checks of R05, ordinary local numerical arithmetic."""
import numpy as np, scipy, json, platform
from scipy.optimize import brentq, minimize
from scipy.special import expit, xlogy
from pathlib import Path
Z=np.array([[0,0],[0,1],[1,0],[1,1]],float); D=Z[:,0]-Z[:,1]; sw=np.array([0,2,1,3]); j=Z[:,None,0]-Z[None,:,0]
def H(p): return -xlogy(p,p)-xlogy(1-p,1-p)
def model(ph,pc,x,y):
    a=np.exp(-y); r=-np.expm1(-y); s=np.sin(x)**2; lam=a*(1-2*s)
    M=np.eye(4)*(1-s); M[np.arange(4),sw]+=s
    pp=a*Z+r*np.array([ph,pc]); B=np.prod(np.where(Z[None,:,:]==1,pp[:,None,:],1-pp[:,None,:]),axis=2); T=M@B
    d=r*(ph-pc)/(1-lam); mh=(ph+pc+d)/2; mc=(ph+pc-d)/2; mu=s*d
    xy=(a*r*(ph*(mc+mu)+pc*(mh-mu))+r*r*ph*pc)/(1-a*a)
    pi=np.array([1-mh-mc+xy,mc-xy,mh-xy,xy]); pneq=mh+mc-2*xy; vd=pneq-d*d; v=s*pneq-mu*mu; C=s*a*(s*vd-2*v)
    vinf=v+2*C/(1-lam); post=pi@M; hr=pneq*H(s)+post@(H(pp[:,0])+H(pp[:,1])); fi=post@((r*ph*(1-ph))**2/(pp[:,0]*(1-pp[:,0])))
    return locals()
def opt(g,k,t0):
    f=lambda x:1/np.sin(x)**2; fp=lambda x:-2*f(x)/np.tan(x)
    def yy(x):
        # solve k*2*e^y/(e^y-1)^2 = -g*f'(x): sinh(y/2)^2=k/(-2*g*f')
        return 2*np.arcsinh(np.sqrt(k/(-2*g*fp(x))))
    def q(x):
        y=yy(x); h=2/np.expm1(y); hp=-h*(1+h/2)
        return f(x)+x*fp(x)+h+y*hp+t0*g*fp(x)
    x0=brentq(lambda x:np.tan(x)-2*x,.8,1.5); x=brentq(q,x0,np.pi/2-1e-12,xtol=1e-14); y=yy(x)
    return x,y,1/((x/g+y/k+t0)*(f(x)+2/np.expm1(y))),q(x)
def main():
    rng=np.random.default_rng(20261203); err={k:0. for k in ['stationary','mean','variance','autocov','asymptotic_variance','finite_N','path_KL','sensor_FI','entropy_rate','optimization']}
    def upd(k,v): err[k]=max(err[k],float(abs(v)))
    for _ in range(300):
        pc,ph=sorted(rng.uniform(.03,.48,2)); x=rng.uniform(.12,1.55); y=rng.uniform(.08,4); m=model(ph,pc,x,y); pi,M,B,T,mu,v,C,lam=[m[k] for k in ['pi','M','B','T','mu','v','C','lam']]
        # independent stationary linear solve
        p=np.linalg.solve(np.eye(4)-T.T+np.ones((4,4)),np.ones(4)); upd('stationary',max(abs(p-pi)))
        A=M*j; J=A@B; J2=(M*j*j)@B; one=np.ones(4); mean=p@J@one; vv=p@J2@one-mean**2; upd('mean',mean-mu);upd('variance',vv-v)
        # fundamental matrix reward covariance (independent route)
        G=np.linalg.inv(np.eye(4)-T+np.outer(one,p)); z=p@J@(G-np.outer(one,p))@J@one
        upd('asymptotic_variance',vv+2*z-m['vinf'])
        for l in (1,2,4,8): upd('autocov',p@J@np.linalg.matrix_power(T,l-1)@J@one-mean**2-C*lam**(l-1))
        N=13; exact=N*vv+2*sum((N-l)*(p@J@np.linalg.matrix_power(T,l-1)@J@one-mean**2) for l in range(1,N)); form=N*v+2*C*((N-1)-N*lam+lam**N)/(1-lam)**2;upd('finite_N',exact-form)
        joint=pi[:,None,None]*M[:,:,None]*B[None,:,:]; rev=pi[None,None,:]*M[:,:,None]*B.T[None,:,:]
        # reversed protocol probabilities, on forward-labeled triples i,j,k: pi[k] B[k,j] M[j,i]
        kl=np.sum(xlogy(joint,np.divide(joint,rev,out=np.ones_like(joint),where=joint>0))); affinity=np.log((1-pc)/pc)-np.log((1-ph)/ph);upd('path_KL',kl-affinity*mu)
        pp=m['pp']; eps=1e-6; b=np.log((1-ph)/ph); plus=model(expit(-b-eps),pc,x,y)['B'];minus=model(expit(-b+eps),pc,x,y)['B'];dB=(plus-minus)/(2*eps); upd('sensor_FI',np.sum(m['post'][:,None]*dB*dB/B)-m['fi'])
        hr=-np.sum(xlogy(pi[:,None]*M,M))-np.sum(xlogy(m['post'][:,None]*B,B));upd('entropy_rate',hr-m['hr'])
    for _ in range(60):
        g,k=np.exp(rng.uniform(-2,2,2));t0=rng.uniform(0,2);x,y,p,res=opt(g,k,t0)
        def obj(v): return (v[0]/g+v[1]/k+t0)*(1/np.sin(v[0])**2+2/np.expm1(v[1]))
        sol=minimize(obj,[1.2,2.],bounds=[(.001,np.pi/2),(.001,50)],method='L-BFGS-B',options={'ftol':1e-13,'gtol':1e-8}); upd('optimization',max(0,1/sol.fun-p));assert abs(res)<1e-9
    x,y,p,res=opt(1,1,.2);ph,pc=expit(-.5),expit(-2); m=model(ph,pc,x,y); N=100; V=N*m['v']+2*m['C']*((N-1)-N*m['lam']+m['lam']**N)/(1-m['lam'])**2
    # exact finite N covariance recurrence checks are float, not certified intervals.
    assert max(err.values())<2e-8,err
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),random_cases=300,optimization_cases=60,max_residuals=err,benchmark=dict(ph=ph,pc=pc,x=x,y=y,T=x+y+.2,mu=m['mu'],gross_power=m['mu']/(x+y+.2),variance_one=m['v'],variance_asymptotic=m['vinf'],variance_100=V,precision_100=(N*m['mu'])**2/V,precision_independent_100=N*m['mu']**2/m['v'],entropy_cycle=1.5*m['mu'],record_entropy_rate=m['hr'],FI_rate_bh=m['fi'],memory_temperature_threshold=(ph-pc)/(H(ph)+H(pc)),memory_temperature_at_max_gross=m['mu']/m['hr'],optimality_residual=res));Path(__file__).with_name('results_r05.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__': main()
