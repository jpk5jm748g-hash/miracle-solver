import numpy as np, json
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import erfcx,ive
from scipy.stats import poisson,skellam
# Conditional one-photon kernel in independent-boson model with constant radiative hazard.
# The bath starts thermal under the excited conditional Hamiltonian; modulus unaffected by displacement.
def gaussian_purity(S,sigma,G,K=36):
    w=poisson.pmf(np.arange(K+1),2*S)
    z=G/(np.sqrt(2*np.arange(1,K+1))*sigma)
    h=np.r_[1.,np.sqrt(np.pi)*z*erfcx(z)]
    lo=float(w@h); hi=lo+poisson.sf(K,2*S)
    q=quad(lambda t:G*np.exp(-G*t-2*S*(-np.expm1(-sigma*sigma*t*t/2))),0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
    assert lo-1e-12<=q<=hi+1e-12
    return {'S':S,'sigma_over_Gamma':sigma/G,'series':lo,'tail_upper':float(poisson.sf(K,2*S)),'quadrature':q,'difference':abs(lo-q)}
def discrete_purity(S,r,K=36):
    n=np.arange(1,K+1)
    lo=ive(0,2*S)+2*np.sum(ive(n,2*S)/(1+(n*r)**2))
    # Difference of independent Pois(S) counts: if |X-Y|>K then X+Y>K.
    tail=poisson.sf(K,2*S)
    return {'S':S,'omega_over_Gamma':r,'series':float(lo),'tail_upper':float(tail)}
phonon=[gaussian_purity(S,sigma,1.) for S in [.1,.5,1.,3.] for sigma in [.1,1.,10.]]
# Illustrative one-mode sensitivity, no assignment of S to a real material.
discrete=[discrete_purity(S,r) for S in [.1,.5,1.] for r in [1.,10.,100.]]
print(json.dumps({'stage':'nonmarkov_Gaussian','rows':phonon,'discrete_rows':discrete},indent=2))
# Independent cavity dynamics: finite clock bounds and integrated extraction using augmented matrix.
rng=np.random.default_rng(20261129); max_violation=0; max_ledger=0
for i in range(350):
    g,G,ki,ke,phi=np.exp(rng.uniform(-3,2,5)); delta=rng.uniform(-5,5); T=np.exp(rng.uniform(-4,2)); k=ki+ke; a=(G+k)/2+phi
    A=np.array([[-G,0,0,-2*g],[0,-k,0,2*g],[0,0,-a,delta],[g,-g,-delta,-a]])
    B=np.zeros((7,7)); B[:4,:4]=A; B[4,1]=ke; B[5,1]=ki; B[6,0]=G
    v=np.zeros(7);v[0]=1; y=expm(B*T)@v
    R=2*g*g*a/(a*a+delta*delta); inf=ke*R/(G*k+(G+k)*R)
    cap=min(inf,ke/k*(-np.expm1(-k*T)),ke*g*g*T**3/3)
    max_violation=max(max_violation,y[4]-cap);max_ledger=max(max_ledger,abs(y[0]+y[1]+sum(y[4:])-1))
assert max_violation<1e-10 and max_ledger<1e-10
print(json.dumps({'stage':'finite_clock','cases':350,'maximum_bound_violation':max_violation,'maximum_ledger_error':max_ledger}))
