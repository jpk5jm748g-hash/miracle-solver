"""Continuum-depth projected synthetic forward tests, calibration and literature arithmetic.
All synthetic trials are labeled; no raw specimen images are claimed.
"""
from pathlib import Path
import json, math, numpy as np
from scipy.linalg import expm
from scipy.constants import hbar,e
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];D=R/'data';F=R/'figures';rng=np.random.default_rng(20261201)
# Periodic lateral coordinate x, k=-4..4, depth z in [0,1]. Dimensionless synthetic model.
ks=np.arange(-4,5);d=len(ks);i0=np.where(ks==0)[0][0]; a=.3;L=1.;M=3.5
# Piecewise-constant in depth (not an arbitrary continuum discretization): exact matrix products for the Galerkin model.
# Known potential has harmonics k=1,2, depth coefficient functions specified on four intervals.
v=np.array([[.8+.3j,.25-.2j],[-.5+.7j,.45+.3j],[.7-.5j,-.3+.3j],[-.4-.6j,.2-.4j]])
Vs=[]
for vv in v:
    A=np.zeros((d,d),complex)
    for i,k in enumerate(ks):
        for j,l in enumerate(ks):
            if k-l in (1,2): A[i,j]=vv[k-l-1]
            if l-k in (1,2): A[i,j]=vv[l-k-1].conjugate()
    Vs.append(A)
# M bounds integral operator norm even in the full continuum, by sum of Fourier coefficients.
M=float(np.max(2*np.sum(abs(v),axis=1)));step=.01;noise=1e-7

def out(lam,u):
    H0=np.diag(a*ks**2+u*ks);U=np.eye(d,dtype=complex)
    for V in Vs:U=expm(-1j*(H0+lam*V)/4)@U
    return np.diag(np.exp(1j*np.diag(H0)))@U

def coeff(k,l):
    if l==0:return np.mean(v[:,k-1])
    z=np.arange(5)/4
    return np.sum(v[:,k-1]*(np.exp(-2j*np.pi*l*z[1:])-np.exp(-2j*np.pi*l*z[:-1]))/(-2j*np.pi*l))
rows=[]
for k in (1,2):
    for ell in range(-3,4):
        u=(-2*np.pi*ell-a*k*k)/k;j=i0+k
        a1=out(step,u)[j,i0];a2=out(2*step,u)[j,i0]
        n1=noise*np.exp(2j*np.pi*rng.random());n2=noise*np.exp(2j*np.pi*rng.random());est=1j*(4*(a1+n1)-(a2+n2))/(2*step)
        target=coeff(k,ell);err=abs(est-target);bound=step**2*M**3+2.5*noise/step
        assert err<=bound
        rows.append([k,ell,u,target.real,target.imag,est.real,est.imag,err,bound])
np.savetxt(D/'v7_continuum_coefficients.csv',rows,delimiter=',',header='k,depth_l,tilt_u,true_real,true_imag,recovered_real,recovered_imag,error,analytic_bound',comments='')
# Depth oscillation instability: full operator analytic bound, projected numerical check via time slices.
# V=cos(x) cos(2*pi*n*z), exact primitive f=sin(2*pi*n*z)/(2*pi*n).
# For input Fourier |k|<=K, bound <= (2*a*L*K+a+|u|)*|lam|/(2*pi*n)+a*lam^2/(2*pi*n)^2.
K=2;u=1.;lam=1.;g=np.diag(np.ones(d-1)/2,1)+np.diag(np.ones(d-1)/2,-1)
H0=np.diag(a*ks**2+u*ks);free=np.diag(np.exp(-1j*np.diag(H0)));osc=[]
for n in (1,2,4,8,16,32):
    steps=256*n;U=np.eye(d,dtype=complex);dt=1/steps
    for j in range(steps):U=expm(-1j*dt*(H0+lam*np.cos(2*np.pi*n*(j+.5)*dt)*g))@U
    err=np.linalg.norm((U-free)[:,abs(ks)<=K],2);bound=(2*a*K+a+abs(u))*abs(lam)/(2*np.pi*n)+a*lam**2/(2*np.pi*n)**2
    osc.append([n,err,bound]);assert err<bound+1e-7
np.savetxt(D/'v7_depth_instability.csv',osc,delimiter=',',header='depth_frequency,projected_midpoint_error,full_continuum_analytic_bound',comments='')
# Material spectral uncertainty example (one known material charge sector).
w=np.array([.7,.2,.1,0]);ds=np.array([1.,0,0,0]);samples=[]
for j in range(1000):
    z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));U,_=np.linalg.qr(z);samples.append(float(np.trace(np.diag(ds)@U@np.diag(w)@U.conj().T).real))
assert min(samples)>=-1e-12 and max(samples)<=.7+1e-12
# Robust relay, including possible incoherent successes. Analytic lower success, conditional error bound.
s=.9995;eps=1e-5;nu=1e-6;m=35
succ=(s-eps)**(2*m);uncond=2*m*eps+m*nu;conditional=2*uncond/s**(2*m)
# Longitudinal localization lower bound from the cyclotron number commutator (orbital model).
B=.03298067;radius=.05;band=9081;local=radius/(2*band);ellB=np.sqrt(hbar/(e*B))
# Bounded-score finite difference confidence, synthetic ideal phase-erasure interferometer, two designs.
# survival path amplitude eta**m, outcomes +/- and loss, p=.5, fixed reference phase pi/2.
alpha=.05;h=.04;shots=200000;eta=.95;designs=[];delta=math.sqrt(math.log(2*(2*3*3)/alpha)/(2*shots))
for passes in (1,4):
    r=eta**passes;vis=math.sqrt(r);surv=(1+r)/2;loss=(1-r)/2
    def prob(th):return np.array([surv/2+vis/2*np.sin(passes*th),surv/2-vis/2*np.sin(passes*th),loss])
    hats=np.array([rng.multinomial(shots,prob(th))/shots for th in (-h,0,h)])
    deriv=(hats[2]-hats[0])/(2*h);third=np.array([vis*passes**3/2]*2+[0]);rad=delta/h+third*h*h/6
    flo=float(np.sum(np.maximum(0,abs(deriv)-rad)**2/np.minimum(1,hats[1]+delta)))
    fexact=passes**2*r/surv
    upperd=min(1,hats[1,2]+delta);lowerd=max(0,hats[1,2]-delta);ratio=flo/upperd;fup=float(np.sum((abs(deriv)+rad)**2/(hats[1]-delta))) if np.all(hats[1]>delta) else float("inf");rup=fup/lowerd if lowerd>0 else float("inf");assert flo<=fexact+1e-9<=fup+1e-8
    designs.append({'passes':passes,'counts':(hats*shots).round().astype(int).tolist(),'F_lower':flo,'F_upper':fup,'F_exact_model':fexact,'damage_lower':lowerd,'damage_upper':upperd,'FI_damage_lower':ratio,'FI_damage_upper':rup,'FI_damage_exact_model':fexact/loss})
# Published aggregate arithmetic (NOT raw-data reanalysis, NOT binomial inference under first-event stopping).
# Susi et al. Nat Commun 7, 13040 (2016): approx 6600 atoms, 337 ejected in mixed isotope study.
published={'source':'https://doi.org/10.1038/ncomms13040','reported_atoms_approx':6600,'reported_ejected_atoms':337,'descriptive_fraction_approx':337/6600,'not_probability_estimate':'field-level stopping and heterogeneous exposure; no individual exposure data acquired'}
res={'inverse':{'max_error':float(max(r[7] for r in rows)),'bound':float(step**2*M**3+2.5*noise/step),'coupling_step':step,'potential_integral_norm_bound':M,'coefficients':len(rows),'noise_amplitude':noise,'model':'exact finite-mode product for piecewise-constant depth potential'},'instability':osc,'damage_spectral':{'sharp_lower':0,'sharp_upper':.7,'sample_min':min(samples),'sample_max':max(samples)},'optics':{'s':s,'epsilon':eps,'incoherent_nu':nu,'passes':m,'coherent_success_lower':succ,'unconditional_diamond_bound':uncond,'conditional_trace_distance_norm_bound':conditional,'orbital_longitudinal_sigma_lower_m':local,'magnetic_length_m':ellB},'FI_certification':{'confidence':1-alpha,'shots_per_setting':shots,'h':h,'probability_radius':delta,'designs':designs},'published_aggregate':published}
(D/'verification_v7.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
fig,axs=plt.subplots(1,2,figsize=(10,3.7));r=np.asarray(rows);axs[0].semilogy(range(1,len(r)+1),r[:,7],'o-',label='Recovered coefficient error');axs[0].semilogy(range(1,len(r)+1),r[:,8],'--',label='Analytic bound');axs[0].set(xlabel='Fourier coefficient index',ylabel='Absolute error');axs[0].legend(fontsize=8);o=np.asarray(osc);axs[1].loglog(o[:,0],o[:,1],'o-',label='Projected numerical data');axs[1].loglog(o[:,0],o[:,2],'--',label='Continuum upper bound');axs[1].set(xlabel='Depth oscillation frequency',ylabel='Exit-map difference');axs[1].legend(fontsize=8);fig.tight_layout();fig.savefig(F/'v7_continuum.pdf');plt.close(fig)
