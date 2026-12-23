import numpy as np
from scipy.linalg import expm
from scipy.stats import binom
from scipy.optimize import minimize_scalar
import json
rng=np.random.default_rng(20261127)
# Single-excitation loss model: [P_e,P_c,Re rho_ec,Im rho_ec]
def A(g,G,k,phi,d):
    a=(G+k)/2+phi
    return np.array([[-G,0,0,-2*g],[0,-k,0,2*g],[0,0,-a,d],[g,-g,-d,-a]])
errs=[]; opts=[]; tails=[]
for _ in range(80):
    g,G,ki,phi=np.exp(rng.uniform(-2,2,4))
    ke=np.exp(rng.uniform(-2,2)); d=rng.uniform(-3,3)
    k=ki+ke; a=(G+k)/2+phi; R=2*g*g*a/(a*a+d*d)
    exact=ke*R/(G*k+(G+k)*R)
    v=np.array([1.,0,0,0]); mat=A(g,G,k,phi,d)
    num=ke*np.linalg.solve(-mat,v)[1]
    errs.append(abs(num-exact))
    kstar=np.sqrt((ki+G)*(ki+4*g*g/G)+2*ki*phi)
    def eta(x):
        k=ki+x; R=4*g*g/(G+k+2*phi)
        return x*R/(G*k+(G+k)*R)
    opt=minimize_scalar(lambda y:-eta(np.exp(y)),bounds=(np.log(kstar)-5,np.log(kstar)+5),method='bounded')
    opts.append(abs(np.exp(opt.x)/kstar-1))
    for T in [0.1,1,5]:
        state=expm(mat*T)@v
        tails.append(state[:2].sum()-np.exp(-min(G,k)*T))
assert max(errs)<1e-12 and max(opts)<1e-5 and max(tails)<1e-12
print(json.dumps({'stage':'cavity','cases':80,'max_formula_error':max(errs),'max_opt_relative_error':max(opts),'max_survival_bound_violation':max(0,max(tails))}))
# independent blocks; arbitrary intra-block correlation; all sites in a block pass together
N=10000; B=100; p=.99; M=N
while binom.sf(N//B-1,M//B,p)<.99: M+=B
print(json.dumps({'stage':'correlated_yield','required':N,'block_size':B,'candidate_sites':M,'yield':float(binom.sf(N//B-1,M//B,p)),'previous_yield':float(binom.sf(N//B-1,M//B-1,p)),'catastrophic_cap':.995}))
# thermal feedback fixed point and analytical stability bound
n=32; L=2*np.eye(n)-np.roll(np.eye(n),1,axis=1)-np.roll(np.eye(n),-1,axis=1)
G=L+2*np.eye(n); p0=rng.uniform(.1,.2,n); alpha=.4
theta=np.linalg.solve(G-alpha*np.eye(n),p0)
assert max(theta)<=max(p0)/(2-alpha)+1e-12
print(json.dumps({'stage':'thermal','n':n,'max_temperature_rise':float(max(theta)),'bound':float(max(p0)/(2-alpha)),'residual':float(np.max(np.abs(G@theta-p0-alpha*theta)))}))
# finite bath displacement tail: exact Poisson truncation probability for coherent displacement
from scipy.stats import poisson
print(json.dumps({'stage':'phonon_cutoff','mean':3.0,'cutoff':24,'tail_probability':float(poisson.sf(24,3.0)),'pure_state_trace_distance':float(np.sqrt(poisson.sf(24,3.0)))}))
