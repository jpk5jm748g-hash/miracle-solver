def fermion_r16_verify():
    import numpy as np
    from scipy.linalg import expm, eigvalsh
    from scipy.special import ndtr
    from itertools import product
    import json
    n=4; beta=.81; U=8.; z=.073
    K=np.zeros((n,n),complex)
    for i,j,phase in [(0,1,.2),(1,2,-.3),(2,3,.4),(3,0,.7)]:
        K[i,j]=-.57*np.exp(1j*phase); K[j,i]=K[i,j].conjugate()
    def restricted(mask):
        sites=[i for i in range(n) if mask>>i&1]; l=len(sites)
        H=np.zeros((1<<(2*l),1<<(2*l)),complex)
        nu=[]; nd=[]
        for a in range(len(H)):
            nu.append((a&((1<<l)-1)).bit_count())
            nd.append((a>>l).bit_count())
            H[a,a]=U*sum((a>>i&1)*(a>>(i+l)&1) for i in range(l))
            for s in range(2):
                for i in range(l):
                    for j in range(l):
                        ii=i+s*l; jj=j+s*l
                        if i==j or not(a>>jj&1) or (a>>ii&1): continue
                        lo,hi=sorted((ii,jj))
                        sign=(-1)**((a>> (lo+1)&((1<<(hi-lo-1))-1)).bit_count())
                        b=a^(1<<ii)^(1<<jj)
                        H[b,a]+=sign*K[sites[i],sites[j]]
        nu=np.array(nu); nd=np.array(nd)
        coeff=np.zeros((n+1,n+1))
        for p in range(l+1):
            for q in range(l+1):
                sel=np.flatnonzero((nu==p)&(nd==q))
                coeff[p,q]=np.exp(-beta*eigvalsh(H[np.ix_(sel,sel)])).sum()
        return coeff
    cs=[restricted(s) for s in range(1<<n)]
    def Z(c,x,y):
        return np.polynomial.polynomial.polyval2d(x,y,c)
    def connected_components(mask):
        out=[]
        while mask:
            a=mask&-mask; c=a
            while True:
                nxt=c
                for i in range(n):
                    if c>>i&1:
                        for j in range(n):
                            if mask>>j&1 and K[i,j]!=0:nxt|=1<<j
                if nxt==c:break
                c=nxt
            out.append(c); mask^=c
        return out
    errs=[]; bounds=[]
    for phase in [0.,.37,1.2]:
        x=z*np.exp(1j*phase); y=z*np.exp(-.43j)
        zs=[Z(c,x,y) for c in cs]
        w=[]
        for s in range(1<<n):
            w.append(sum((-1)**(s.bit_count()-r.bit_count())*zs[r] for r in range(1<<n) if r&s==r))
        val=sum(np.prod([w[c] for c in connected_components(s)]) for s in range(1<<n))
        errs.append(float(abs(val-zs[-1])/abs(zs[-1])))
    ang=np.exp(2j*np.pi*np.arange(n+1)/(n+1))
    grid=np.array([[Z(cs[-1],z*a,z*b) for b in ang] for a in ang])
    rec=np.fft.fft2(grid).real/(n+1)**2
    exact=cs[-1]*z**(np.arange(n+1)[:,None]+np.arange(n+1)[None,:])
    fourier=float(np.max(abs(rec-exact)))
    delta=6; R=32*delta**2; x=.25
    q=2*np.exp(1+2*x)/R
    alpha=(delta+1)*2*x*q/(1-delta**2*q)**2
    atom=[]
    for a in (8.,32.,64.):
        M=8
        p0=1/(1+np.exp(a/2))
        flip=2*(p0+ndtr(-np.sqrt(a))+ndtr(-np.sqrt(a*(1-1/M))))
        atom.append([a,float(p0),float(flip)])
    g=2.75; xs=np.array([.5,1+2*g]); ps=np.array([4*g,1])/(1+4*g)
    moment_err=float(max(abs(ps@xs-1),abs(ps@(xs**2)-(1+g))))
    assert max(errs)<1e-12 and fourier<1e-12 and alpha<1 and moment_err<1e-12
    result=dict(status="PASS",support_relative_errors=errs,fourier_absolute_error=fourier,kp_alpha=float(alpha),atomic_flip_upper=atom,moment_error=moment_err)
    print(json.dumps(result,indent=2))

def fermion_r16_global_verify():
    import numpy as np
    import json
    from itertools import product
    N=2; M=3; d=N*M; g=.3
    E=np.array([[1.,.2],[.2,1.]])
    xs=np.array([.5,1+2*g]); ps=np.array([4*g,1])/(1+4*g)
    states=np.array(list(product((0,1),repeat=d)))
    w=[]
    for s in states:
        B=np.eye(N)
        for l in range(M): B=E@np.diag(xs[s[l*N:(l+1)*N]])@B
        w.append(np.prod(ps[s])*np.linalg.det(np.eye(N)+B)**2)
    pi=np.array(w); pi/=pi.sum()
    eta=1/(16*d)
    rng=np.random.default_rng(20261129)
    cache={}
    def step(prefix):
        if prefix not in cache:
            k=len(prefix)
            a=np.array([pi[(states[:,:k]==prefix).all(axis=1)&(states[:,k]==v)].sum() for v in (0,1)])
            a*=1+rng.uniform(-eta,eta,2)
            cache[prefix]=a/a.sum()
        return cache[prefix]
    q=np.array([np.prod([step(tuple(s[:k]))[s[k]] for k in range(d)]) for s in states])
    P=np.minimum(q[None,:],pi[None,:]*q[:,None]/pi[:,None])
    P+=np.diag(1-P.sum(axis=1))
    stationarity=float(np.max(np.abs(pi@P-pi)))
    detailed=float(np.max(np.abs(pi[:,None]*P-pi[None,:]*P.T)))
    minor=float(np.min(P/pi[None,:]))
    tv=.5*np.abs(q-pi).sum()
    accept=float(np.sum(np.minimum(pi[:,None]*q[None,:],q[:,None]*pi[None,:])))
    nu=pi*(1+.4*(states[:,0]-.5)); nu/=nu.sum(); C=float(np.max(nu/pi))
    warm_tv=float(.5*np.abs(nu@P-pi).sum())
    from scipy.linalg import expm
    z=.0005; beta=.81; t=.002
    K=np.array([[0,-t,0],[-t,0,-t],[0,-t,0]])
    Z=[]
    for s in range(8):
        ids=[i for i in range(3) if s>>i&1]
        Z.append(np.linalg.det(np.eye(len(ids))+z*expm(-beta*K[np.ix_(ids,ids)]))**2 if ids else 1.)
    w=[sum((-1)**(s.bit_count()-r.bit_count())*Z[r] for r in range(8) if r&s==r) for s in range(8)]
    coeff=np.array([1.,w[1]+w[2]+w[4],w[3]+w[5]+w[6],w[7]])
    logc=np.zeros(13)
    for k in range(1,13):
        logc[k]=(k*coeff[k] if k<len(coeff) else 0.)/k-sum(j*logc[j]*coeff[k-j] for j in range(1,k) if k-j<len(coeff))/k
    trunc=float(abs(logc.sum()-np.log(Z[-1])))
    assert stationarity<1e-12 and detailed<1e-12 and minor>.5 and accept>=1-2*tv-1e-12 and warm_tv<=(2*C+1)*tv+1e-12 and trunc<1e-12
    print(json.dumps(dict(status="PASS",states=len(states),stationarity=stationarity,detailed_balance=detailed,min_transition_to_target_ratio=minor,proposal_tv=float(tv),stationary_acceptance=accept,warm_tv=warm_tv,warm_bound=float((2*C+1)*tv),truncated_log_error=trunc),indent=2))

if __name__ == '__main__':
    fermion_r16_verify()
    fermion_r16_global_verify()
