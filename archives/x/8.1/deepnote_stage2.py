import numpy as np, json
from scipy.optimize import brentq
from scipy.stats import binom
rng=np.random.default_rng(20261128)
# Exact box minimum: independent intervals, bounded detuning; two dephasing endpoints
g0,G,ki,D=4.,1.2,.15,1.3
phis=[.03,.2]
def eta(g,G,ki,phi,delta,x):
    k=ki+x; a=(G+k)/2+phi
    return x/(G+k+G*k/(2*g*g)*(a+delta*delta/a))
def robust(x): return min(eta(g0,G,ki,p,D,x) for p in phis)
def H(x,p):
    k=ki+x; a=(G+k)/2+p; c=G/(2*g0*g0)
    F=G+k+c*k*(a+D*D/a)
    Fp=1+c*(a+D*D/a+k*(1-D*D/a**2)/2)
    return F-x*Fp
roots=[brentq(lambda x:H(x,p),1e-8,100) for p in phis]
candidates=roots.copy()
if ((G+ki)/2+phis[0])*((G+ki)/2+phis[1])<D*D:
    candidates.append(brentq(lambda x:((G+ki+x)/2+phis[0])*((G+ki+x)/2+phis[1])-D*D,0,100))
xstar=max(candidates,key=robust)
viol=0.
for _ in range(5000):
    g=rng.uniform(4,6); G1=rng.uniform(.8,1.2); ki1=rng.uniform(.08,.15); p=rng.uniform(.03,.2); d=rng.uniform(-1.3,1.3); x=np.exp(rng.uniform(-3,4))
    viol=max(viol,robust(x)-eta(g,G1,ki1,p,d,x))
assert viol<1e-12
print(json.dumps({'stage':'robust','xstar':xstar,'worst_case_eta':robust(xstar),'candidates':candidates,'random_checks':5000,'max_violation':viol}))
# Periodic dimensionless vector Maxwell resolvent: Fourier symbol |k|^2 I-kk^T-z I
# The Gaussian source has finite support in this manufactured example, not an actual ring or wafer.
m=5; ix=np.arange(-m,m+1); K=np.stack(np.meshgrid(ix,ix,ix,indexing='ij'),-1).reshape(-1,3)
z=6.0+.4j; k2=np.sum(K*K,axis=1)
f=np.exp(-.22*k2)[:,None]*np.array([1.,.3j,.7])
symbol=k2[:,None,None]*np.eye(3)-K[:,:,None]*K[:,None,:]-z*np.eye(3)
E=np.linalg.solve(symbol,f[...,None])[...,0]; Eapprox=E.copy(); Eapprox[np.max(abs(K),axis=1)>2]=0
res=np.linalg.norm(np.einsum('nij,nj->ni',symbol,Eapprox)-f); err=np.linalg.norm(Eapprox-E)
assert err<=res/abs(z.imag)+1e-12
print(json.dumps({'stage':'periodic_Maxwell','modes':len(K),'field_error':err,'residual':res,'coercive_bound':res/abs(z.imag)}))
# Optimal heralded purification under a single success Kraus operator, finite spectrum.
lamb=np.array([.82,.12,.06]); Kf=np.diag([1.,0,0]); rho=np.diag(lamb)
out=Kf@rho@Kf.conj().T
print(json.dumps({'stage':'single_Kraus_filter','success':float(np.trace(out)),'conditional_purity':float(np.trace(out@out)/np.trace(out)**2),'input_purity':float(np.trace(rho@rho))}))
# Worst-case local-routing yield: 100 independent tiles, each needs 100 emitters.
m=100
while 100*binom.cdf(99,m,.99)>.01:m+=1
print(json.dumps({'stage':'tile_yield','tiles':100,'required_per_tile':100,'candidates_per_tile':m,'total_candidates':100*m,'union_lower_bound':1-100*float(binom.cdf(99,m,.99)),'independent_exact_yield':float(binom.sf(99,m,.99)**100)}))
