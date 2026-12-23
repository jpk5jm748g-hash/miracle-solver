"""Independent V10 dimensionless floating-point checks; not experimental data.
No external solver is needed. The analytic theorems do not depend on sampling.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import sici
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parent
rng = np.random.default_rng(20261127)
N = 12000
# Lambda=1. Include low-momentum samples spanning 12 decades, both signs.
r = np.r_[np.geomspace(1e-12,.25,N//2), rng.uniform(.25,1,N//2)]
t = np.where(r<=.25,rng.uniform(.5,.625,N),rng.uniform(1/32,1/16,N))
c = rng.uniform(0,.5,N)
sn = np.sqrt(1-c*c)*rng.choice([-1,1],N)
s = r+t
P = np.sqrt(r*r+t*t+2*r*t*c)
# p1 in the total momentum frame, p2=(P,0)-p1.
p1 = np.stack([r*(r+t*c)/P,-r*t*sn/P],axis=1)
p2 = np.stack([P-p1[:,0],-p1[:,1]],axis=1)
z = rng.uniform(-.25,.25,N)
sphi = np.sqrt(1-z*z)*rng.choice([-1,1],N)
# Cancellation-free evaluation of s^2-P^2.
p3 = np.stack([(P+s*z)/2,np.sqrt(2*r*t*(1-c))*sphi/2],axis=1)
p4 = np.stack([P-p3[:,0],-p3[:,1]],axis=1)
r3=(s+P*z)/2
r4=(s-P*z)/2
q=np.linalg.norm(p3-p1,axis=1)
E=np.abs(r3-r)
cos13=np.sum(p1*p3,axis=1)/(r*r3)
# Exact identity avoids subtracting almost equal q and E at r->0.
ratio=2*r3*(1-cos13)/(q+E)
qmax=17/32*(1+np.sqrt(17/32))
assert np.max(np.abs(np.linalg.norm(p1,axis=1)-r))<2e-15
assert np.max(np.abs(np.linalg.norm(p2,axis=1)-t))<2e-15
assert np.max(np.abs(np.linalg.norm(p3,axis=1)-r3))<2e-15
assert np.max(np.abs(np.linalg.norm(p4,axis=1)-r4))<2e-15
assert np.min(q)>=1/96 and np.max(q)<=qmax
assert np.min(ratio)>0 and np.max(np.abs(q-E-r*ratio))<2e-15
assert np.max(r3)<1 and np.max(r4)<1
low=r<1e-8
low_diff=float(np.max(np.abs(ratio[low]-(1-c[low]))))
assert low_diff<1e-3

# Exact flat continuum spectral model; quadrature illustrates analytic bound.
J=.2; Omega=1.; T=1.
mem=[]
for lam in [.2,.1,.05,.025]:
    bound=J*lam**2/Omega*(np.pi+2+4*np.log(Omega*T/lam**2))
    # Integrate on unscaled time, split at sine extrema. No dynamical solver.
    end=Omega*T/lam**2
    cuts=np.r_[0.,np.arange(np.pi,end,np.pi),end]
    val=lam**2/Omega*sum(quad(lambda x: abs(J*(np.pi-2*sici(x)[0])),a,b,epsabs=1e-11)[0] for a,b in zip(cuts[:-1],cuts[1:]))
    assert val<=bound+1e-12
    mem.append(dict(lam=lam,primitive_error=float(val),analytic_upper=float(bound)))

# Characteristic contraction and residual prefactor. Check the integral of
# the norm envelope, and the exact terminal work identity on synthetic data.
Tf=1.; M=1.; cstar=.5; chi=1-cstar
k=(1-np.exp(-M*Tf))/(1-chi*np.exp(-M*Tf)); D=k/M
assert 0<k<1
sums=sum(chi**n*(np.exp(-M*n*Tf)-np.exp(-M*(n+1)*Tf))/M for n in range(80))
assert abs(sums-D)<1e-14
c0=rng.uniform(cstar,1,N); a0=rng.normal(size=N); up=rng.normal(size=N)
um=(1-c0)*up+c0*a0
power_err=float(np.max(np.abs(a0*(um-up)-.5*(um**2-up**2)-c0*(1-c0/2)*(a0-up)**2)))
assert power_err<3e-14

out={"scope":"dimensionless floating-point sample checks; no external solver or experimental data", "geometry":{"samples":N,"q_min_sample":float(q.min()),"q_max_sample":float(q.max()),"q_max_proved":float(qmax),"min_delta_over_r_sample":float(ratio.min()),"small_r_limit_max_difference":low_diff},"memory":{"J":J,"Omega":Omega,"T":T,"tests":mem},"transport":{"M":M,"Tf":Tf,"cstar":cstar,"contraction_upper":float(k),"bulk_source_residual_factor":float(D/(1-k)),"boundary_residual_factor":float(np.sqrt(Tf)/cstar/(1-k)),"terminal_identity_max_abs_error":power_err}}
(ROOT/'premeasurement_v10.json').write_text(json.dumps(out,indent=2)+'\n')
g=out['geometry']; tr=out['transport']
rows='\n'.join(f"{m['lam']:.3f} & {m['primitive_error']:.8g} & {m['analytic_upper']:.8g} \\\\" for m in mem)
(ROOT/'v10_results.tex').write_text(r'\begin{table}[htbp]\centering\small'+'\n'+r'\caption{V10 integrated primitive error in the exact flat-spectrum continuum benchmark ($J=0.2$, $\Omega=T=1$). The upper bound is analytic; the first error column is floating-point quadrature.}'+'\n'+r'\begin{tabular}{rrr}\hline $\lambda$ & $\mathcal E_\lambda(1)$ & Analytic upper bound\\\hline'+'\n'+rows+'\n'+r'\hline\end{tabular}\end{table}'+'\n'+f"The {N:,} sampled retained events have transfer magnitudes between {g['q_min_sample']:.6g} and {g['q_max_sample']:.6g} for unit cutoff, and sampled minimum $(q-|E|)/r={g['min_delta_over_r_sample']:.6g}$. These are not certified minima. The analytic contraction upper bound at $M T_f=1$, $c_*=1/2$ is {tr['contraction_upper']:.8f}. In these units the bulk residual prefactor is {tr['bulk_source_residual_factor']:.8f} and the boundary residual prefactor is {tr['boundary_residual_factor']:.8f}. The local terminal power identity passed {N:,} sampled evaluations.\n")
print(json.dumps(out,indent=2))
