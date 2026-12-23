def qtur_r01():
    import numpy as np
    from scipy.linalg import expm
    from scipy.optimize import brentq
    rng=np.random.default_rng(712)
    worst=1.
    for _ in range(1000):
        p,q=rng.dirichlet(np.ones(8),2)
        dp,dq=p*(rng.normal(size=8)),q*(rng.normal(size=8))
        dp-=p*dp.sum(); dq-=q*dq.sum()
        m=(p+q)/2; u=(p-q)/(p+q); s=(dp+dq)/(p+q)
        a=rng.normal(size=(8,3)); a-=m@a
        v=a.T@(m[:,None]*a); d=m@(u[:,None]*a); g=m@(s[:,None]*a)
        j=np.sum((p-q)*np.log(p/q))/2
        t=brentq(lambda x:2*x*np.arctanh(x)-j,0,1-1e-14)
        c=m@(u*s); I=m@(s*s)
        B=np.block([[v,d[:,None],g[:,None]],[d[None,:],np.array([[t*t,c]])],[g[None,:],np.array([[c,I]])]])
        worst=min(worst,np.linalg.eigvalsh(B)[0])
    # finite quantum swap and exact reverse ratio
    ph=1/(1+np.exp(.5)); pc=1/(1+np.exp(2.))
    s=np.sin(.8)**2; P=s*ph*(1-pc); Q=s*pc*(1-ph)
    A=1.5; mu=P-Q; var=P+Q-mu*mu; sig=A*mu
    print(dict(cases=1000,min_eigenvalue=float(worst),swap_mean=float(mu),swap_variance=float(var),sigma=float(sig),classical_TUR_product=float(sig*var/mu**2),dft_residual=float(abs(np.log(P/Q)-A)),optimal_swap_phase=float(brentq(lambda x:np.tan(x)-2*x,.1,1.56))))
qtur_r01()
del qtur_r01