"""Numerical diagnostics for the exact finite-device Wick expansion (not intervals)."""
from device_model_v5 import *
rng=np.random.default_rng(526)
B=np.array([.5,-.5,0.,0.]); U=A1@B
DIF=B[:,None]-B[None,:]; SQUARE=B[:,None]**2-B[None,:]**2
Q=lambda G:(dT(G,U)*DIF-.5*dT(G,np.ones(N))*SQUARE).sum(axis=1)
# coefficient of t^2 in directional Taylor series of Q(H+tD)
def q2(D):
    gs=[G]
    for k in range(2):gs.append((gs[-1]*D[None,:])@G)
    def dt2(Bdiag):
        bs=[sum((gs[i]*Bdiag[None,:])@gs[n-i] for i in range(n+1)) for n in range(3)]
        return np.array([[2*gamma**2*sum(np.vdot(gs[i][np.ix_(p,q)],bs[2-i][np.ix_(p,q)]).real for i in range(3)) for q in masks] for p in masks])
    return (dt2(U)*DIF-.5*dt2(np.ones(N))*SQUARE).sum(axis=1)
pos=np.array(sites);cov=np.exp(-np.sum((pos[:,None,:]-pos[None,:,:])**2,axis=-1)/2);C=np.linalg.cholesky(cov)
wick2=sum(q2(np.repeat(C[:,i],2)) for i in range(M))
print('clean Q',Q(G),'unit covariance second Taylor',wick2,flush=True)
Z=rng.standard_normal((128,M));Z=np.r_[Z,-Z] # antithetic samples, descriptive mean only
with open(P/'gaussian_v5.csv','w') as f:
    w=csv.writer(f);w.writerow(['sigma','terminal','clean_Q','second_order_prediction','antithetic_sample_mean'])
    for sig in [.01,.05]:
        sample=np.array([Q(green(mu,np.repeat(sig*C@z,2))) for z in Z]);mean=sample.mean(axis=0)
        for p in range(4):w.writerow([sig,p,Q(G)[p],Q(G)[p]+sig**2*wick2[p],mean[p]])
        print('sigma',sig,'sample mean',mean,'Wick2',Q(G)+sig**2*wick2,flush=True)
