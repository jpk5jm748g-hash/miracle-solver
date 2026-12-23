#!/usr/bin/env python3
"""R6: exact Fraction certificates and separately labelled floating cross-checks."""
from fractions import Fraction as Q
from pathlib import Path
import json, math, platform, itertools
import numpy as np
import scipy
from scipy.linalg import eigh, expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
out={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__},'scope':'Analytic theorems in r6_extension.tex. Exact Fraction checks are distinguished from finite-matrix floating cross-checks; synthetic parameters.'}
# Two-level exact rational enclosure for x/Delta=0.1.
y=Q(1,100); quartic=-y+y*y; rem=2*y**3
# g is (1-sqrt(1+4y))/2; check squared endpoints exactly.
lo=quartic-rem; hi=quartic
assert (1-2*hi)**2 <= 1+4*y <= (1-2*lo)**2
out['dipole']={'x_over_gap':'1/10','quartic_energy_over_gap':str(quartic),'rigorous_lower':str(lo),'rigorous_upper':str(hi),'absolute_error_upper':str(rem),'exact_energy_float':(1-math.sqrt(1+4*float(y)))/2}
# R6 selective pulse trace-distance majorant. Bound sqrt(5), sqrt(6) by 3, pi/2 by 2.
M=4; u=Q(1,10**7); d=Q(1,10**16); r=Q(1,10**17); chi=Q(1)
k=6*u/chi; tau=2/u
err=k*(1+tau*(18*u+2*d*(M+1)+2*r*(M+2)))+tau*(d*M+r*(M+1))
f=1-2*M*err
assert f>Q(99982,100000)
out['selective_pulse_exact']={'M':M,'u':str(u),'down':str(d),'up':str(r),'chi':str(chi),'pulse_time_upper':str(tau),'total_time_upper':str(2*M*tau),'single_trace_distance_upper':str(err),'fidelity_lower_fraction':str(f),'fidelity_lower_display':float(f)}
# Optimized rational envelope and large-cat compressed single-up recovery pulse.
u2=Q(2,10**9); k2=6*u2; t2=2/u2
err2=k2*(1+t2*(18*u2+2*d*(M+1)+2*r*(M+2)))+t2*(d*M+r*(M+1))
f2=1-2*M*err2
assert f2>Q(9999928,10000000)
out['selective_pulse_optimized_certificate']={'u':str(u2),'total_time_upper':str(2*M*t2),'fidelity_lower_fraction':str(f2),'fidelity_lower_display':float(f2)}
uc=Q(1,3000); dc=Q(1,10000); rc=Q(1,10**9); tc=1/(293*uc); kc=3*uc
errc=kc*(1+tc*(10*uc+4*dc+6*rc))+tc*(dc+2*rc)
fc=1-errc
assert fc>Q(99793,100000)
out['compressed_large_cat_single_up']={'mu':293**2,'M':1,'u':str(uc),'d':str(dc),'r':str(rc),'pulse_time_upper':str(tc),'rotation_fidelity_lower_fraction':str(fc),'rotation_fidelity_lower_display':float(fc),'scope':'Only the compressed pulse; assumes exact complete record and outer Kerr/displacement operations.'}
# Mixed record algebra check, finite numerical cutoff; do not infer full-space proof from this.
Lmix=42; nn=np.arange(Lmix+1); aa=np.diag(np.sqrt(np.arange(1,Lmix+1)),1); ad=aa.T
alpha0=1.4+.3j; tt=math.pi/2; sr=.04; beta0=alpha0*np.exp(-sr*tt/2)
vv=np.array([np.exp(-abs(alpha0)**2/2)*alpha0**j/math.sqrt(math.factorial(j)) for j in nn],complex)
rec=[(.15,1),(.4,-1),(.7,1),(1.1,-1)]; prev=0
for tm,sgn in rec:
    vv=np.exp((-1j*nn*nn-sr*nn/2)*(tm-prev))*vv; vv=(ad if sgn==1 else aa)@vv; prev=tm
vv=np.exp((-1j*nn*nn-sr*nn/2)*(tt-prev))*vv
vv=np.exp(1j*tt*nn*nn-2j*nn*sum(tm*sgn for tm,sgn in rec))*vv; vv/=np.linalg.norm(vv)
compressed=expm(-beta0*ad+beta0.conjugate()*aa)@vv
qtail=float(np.linalg.norm(compressed[3:])**2)
assert qtail<1e-20
out['mixed_record_compression_float']={'cutoff':Lmix,'upward_count':2,'tail_probability_above_2':qtail,'scope':'Finite matrix floating cross-check'}
# Floating finite-matrix cross-check: closed pulse, more moderate amplitude for numerical stability.
rng=np.random.default_rng(6)
v=rng.normal(size=M+1)+1j*rng.normal(size=M+1); v=v/np.linalg.norm(v)
rows=[]
for drive in [0.01,0.003,0.001,0.0003]:
    j=1; t=math.pi/(2*drive*math.sqrt(j+1)); vals=[]
    for L in [24,40]:
        n=np.arange(L+1); a=np.diag(np.sqrt(np.arange(1,L+1)),1)
        D=n*n-(2*j+1)*n
        ev,vec=eigh(np.diag(D)+drive*(a+a.T))
        vv=np.pad(v,(0,L-M)); actual=np.exp(1j*D*t)*(vec@(np.exp(-1j*ev*t)*(vec.T@vv)))
        ideal=vv.copy(); ideal[j]=-1j*vv[j+1]; ideal[j+1]=-1j*vv[j]
        dist=math.sqrt(max(0,1-abs(np.vdot(ideal,actual))**2))
        bound=2*drive*math.sqrt(M+1)*(1+t*(4*drive*math.sqrt(M+2)+2*drive*math.sqrt(M+1)))
        assert dist<=bound+1e-10
        vals.append(dist)
    rows.append({'u_over_chi':drive,'trace_distance_L24':vals[0],'trace_distance_L40':vals[1],'analytic_full_space_bound':bound,'cutoff_difference':abs(vals[0]-vals[1])})
out['selective_pulse_float']=rows
# Finite-duration taps: exact lower bound from no missed counts, rational majorant exp(-x)>=1-x.
C=Q(99,100)**2; mu=Q(100); eta=Q(999,1000); exponent=(1-eta)*mu*(C**-2-1); lower=1-exponent
assert lower>Q(9958,10000)
out['tap_exact']={'C':str(C),'target_mean':str(mu),'eta':str(eta),'missed_mean':str(exponent),'fidelity_lower_fraction':str(lower),'fidelity_lower_display':float(lower),'exponential_bound_display':math.exp(-float(exponent))}
# Floating finite matrix trajectory test for smaller target mean; exact count instrument (all counts kept).
L=32; n=np.arange(L+1); T=math.pi/2; times=[T/3,2*T/3]; c=.95; sn=math.sqrt(1-c*c); beta=math.sqrt(4); alpha=beta/(c*c)
def coh(a): return np.array([math.exp(-abs(a)**2/2)*a**j/math.sqrt(math.factorial(j)) for j in n],complex)
def tap(v,k):
    w=np.zeros_like(v)
    for j in range(k,L+1): w[j-k]=v[j]*math.sqrt(math.comb(j,k))*c**(j-k)*(-1j*sn)**k
    return w
v0=coh(alpha); target=np.exp(-1j*T*n*n)*coh(beta); target/=np.linalg.norm(target)
p=0.; F=0.; maximum=0.
for k in range(L+1):
    v1=tap(np.exp(-1j*times[0]*n*n)*v0,k)
    for l in range(L-k+1):
        v2=tap(np.exp(-1j*(times[1]-times[0])*n*n)*v1,l)
        v2=np.exp(-1j*(T-times[1])*n*n+2j*(k*times[0]+l*times[1])*n)*v2
        pp=float(np.vdot(v2,v2).real); ff=abs(np.vdot(target,v2))**2
        p+=pp; F+=ff
        if pp>1e-8: maximum=max(maximum,1-ff/pp)
assert abs(p-np.vdot(v0,v0).real)<1e-12 and F>0.9999999999
out['tap_float']={'cutoff':L,'target_mean':4,'total_record_probability':p,'unconditional_projector_probability':F,'worst_record_infidelity_for_p_above_1e-8':maximum}
# Fourier Galerkin test on a symmetry-invariant two-boson subspace of T^3.
# v=cos(x1-y1), relative m, opposite momenta. K=2m^2, V nearest-neighbor 1/2.
def relative_orbit(L,t):
    k=np.arange(-L,L+1); H=np.diag(2*k*k)+.5*np.diag(np.ones(2*L),1)+.5*np.diag(np.ones(2*L),-1)
    e,U=eigh(H); return U@(np.exp(-1j*t*e)*U[L,:])
Tuv=2.; Lref=60; ref=relative_orbit(Lref,Tuv); uv=[]
for L in [1,2,3,4,6,8]:
    vv=np.pad(relative_orbit(L,Tuv),(Lref-L,Lref-L)); error=float(np.linalg.norm(vv-ref)); bound=(1+Tuv)/L
    assert error<bound
    uv.append({'Lambda':L,'error_vs_cutoff60':error,'analytic_bound':bound})
out['uv_float']={'potential':'cos(x1-y1)','E':0,'B_n':1,'time':Tuv,'reference_cutoff':Lref,'comparisons':uv}
# Nonlinear continuum relaxation: rational certificate n=2, a norm bound independent of bath dimension.
npart=2; g=Q(1,2); gamma=Q(1,5); chi2=Q(1,10); Lnorm=npart*(2+g+gamma/2)+chi2*npart**2
tau=min(1/Lnorm,g/(4*Lnorm**2)); delta=gamma*g*g*tau**3/192
assert 0<delta<1
out['continuum_contraction_exact']={'n':npart,'norm_upper':str(Lnorm),'g':str(g),'gamma':str(gamma),'chi':str(chi2),'tau':str(tau),'delta':str(delta),'delta_display':float(delta)}
# Small discretizations are consistency checks, not a numerical proof of continuum contraction.
cont=[]
for nb in [2,4,8]:
    freq=np.linspace(1,2,nb,endpoint=False)+.5/nb; h=np.diag(np.r_[1.,freq]); h[0,1:]=h[1:,0]=.5/math.sqrt(nb)
    basis=[]
    for a,b in itertools.combinations_with_replacement(range(nb+1),2):
        occ=[0]*(nb+1); occ[a]+=1; occ[b]+=1; basis.append(tuple(occ))
    idx={p:i for i,p in enumerate(basis)}; HH=np.zeros((len(basis),len(basis))); DD=np.zeros(len(basis))
    for k,p in enumerate(basis):
        HH[k,k]=np.dot(np.diag(h),p)+float(chi2)*p[0]**2; DD[k]=float(gamma)*(2-p[0])
        for a in range(nb+1):
            for b in range(nb+1):
                if a==b or not p[b] or h[a,b]==0: continue
                pp=list(p); pp[b]-=1; pp[a]+=1
                HH[idx[tuple(pp)],k]+=h[a,b]*math.sqrt(p[b]*(p[a]+1))
    assert np.linalg.norm(HH-HH.T)<1e-12
    t=2.; U=expm((-1j*HH-np.diag(DD)/2)*t); prob=float(np.linalg.norm(U,2)**2)
    ub=math.exp(math.floor(t/float(tau))*math.log1p(-float(delta)))
    assert prob<=ub+1e-12
    cont.append({'bath_modes':nb,'two_excitation_dimension':len(basis),'time':t,'no_count_norm_squared':prob,'analytic_iterated_upper':ub})
out['continuum_float']=cont
# Exact information/energy frontier: W0=c'=1, xi=1/4, y*=1.
W=Q(1); cp=Q(1); xi=Q(1,4); yy=Q(1)
assert W-2*xi*W*yy-2*xi*cp*yy*yy==0
# Alternating Taylor sums for exp(-1/2), odd partial sum lower and even upper.
def exsum(k): return sum(((-Q(1,2))**j/Q(math.factorial(j)) for j in range(k+1)),Q(0))
Lratio=exsum(13)/2; Uratio=exsum(12)/2
assert Lratio<Uratio and Uratio-Lratio<Q(1,10**12)
out['energy_ratio_exact']={'y_star':str(yy),'normalized_ratio_lower_fraction':str(Lratio),'normalized_ratio_upper_fraction':str(Uratio),'lower_display':float(Lratio),'upper_display':float(Uratio),'required_peak_acceleration_normalized':60}
# Figure: resource optimum. This is dimensionless normalized illustrative data.
xx=np.linspace(0,6,401); zz=xx*np.exp(-.5*xx)/(1+xx)
fig,ax=plt.subplots(figsize=(5.6,3.25)); ax.plot(xx,zz,label=r'$y e^{-y/2}/(1+y)$'); ax.plot([1],[math.exp(-.5)/2],'o',label='Exact optimum'); ax.set(xlabel=r'Integrated separation squared $y$ (normalized)',ylabel='Normalized QFI per gross work'); ax.legend(frameon=False); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(ROOT/'r6_energy.pdf'); plt.close(fig)
fig,ax=plt.subplots(figsize=(5.6,3.25)); ax.loglog([z['u_over_chi'] for z in rows],[z['trace_distance_L40'] for z in rows],'o-',label='Finite matrix check'); ax.loglog([z['u_over_chi'] for z in rows],[z['analytic_full_space_bound'] for z in rows],'s--',label='Full-space analytic bound'); ax.set(xlabel=r'Drive/Kerr ratio $u/|\chi|$',ylabel='Trace distance'); ax.grid(alpha=.2,which='both'); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(ROOT/'r6_pulse.pdf'); plt.close(fig)
(ROOT/'r6_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2)); print('ALL R6 ASSERTIONS PASSED')
