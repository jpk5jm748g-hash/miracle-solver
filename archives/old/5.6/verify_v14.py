"""V14 exact algebra and reproducible synthetic regressions (not certified stationary sampling).
Run locally with numpy, scipy, sympy, numba and matplotlib; no external solver.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math, platform
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from numba import njit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
# Exact finite-K harmonic Lyapunov identity, including all boundary corrections.
P,nstar,R0,gam0,gamR,K,n,r,Rs,loss,ie,iv,ivprod=sp.symbols('P nstar R0 gam0 gamR K n r Rs loss ie iv ivprod',positive=True)
# Rs=sum R_i; loss=sum (gamma_i-R_i*nstar)rho_i; ivprod=sum R_i*rho_i 1_{v=0}.
orig=P-gamR*n-loss-nstar*ivprod-r*R0*n+r*gam0*(1-ie)-nstar*P/(n+1/K)+nstar*gamR*(1-iv)+nstar*Rs*(1-iv)/K
# orig also includes cancellation of the total stimulated loss; loss already means gap.
rdef=(P-gamR*nstar)/gam0
orig=orig.subs({R0:gam0/nstar,r:rdef})
target=-P*(n+1/K-nstar)**2/(nstar*(n+1/K))-loss-rdef*gam0*ie-nstar*gamR*iv-nstar*ivprod-nstar*Rs*iv/K+(P/nstar+nstar*Rs)/K
assert sp.simplify(orig-target)==0
# Symmetric compositions: check factorial moments exactly for d=2,3,4, U<=12.
def comps(U,d):
    if d==1:yield (U,);return
    for u in range(U+1):
        for tail in comps(U-u,d-1):yield (u,)+tail
for d in (2,3,4):
    for U in range(13):
        a=list(comps(U,d));N=len(a)
        assert N==math.comb(U+d-1,d-1)
        assert F(sum(z[0] for z in a),N)==F(U,d)
        assert F(sum(z[0]*(z[0]-1) for z in a),N)==F(2*U*(U-1),d*(d+1))
# Exact conditional balance for uniform weak compositions.
for d in (2,3,4):
    for U in range(1,10):
        for z in comps(U,d):
            assert sum(z)==U # total incoming birth weight U
            assert sum(i+1 for i in z)==U+d # incoming death weight U+d
        assert F(U,math.comb(U+d-2,d-1))==F(U+d-1,math.comb(U+d-1,d-1))
# Phase normal form constants.
kap,D,g,gr,R,gamma,rho,G=map(F,['.1','.5','1','.45','1','1','1.4','2.4']);a=F(39,10)
assert -gr-a*R/2+G==0 and g==gamma
assert kap+a*D==F(41,20) and D-a*kap==F(11,100) and 2*kap+2*a*D==F(41,10)
# Full complex field (not a projected polar ODE), Fourier collocation on slow ring.
# Source field detuning is -eps^2 * phi_T, smooth, finite amplitude initial phase.
q=15*np.pi/16; L=16.; nu=2.05; b=-.11; Tf=.4

def phase_case(eps,N,dt):
    X=np.arange(N)*L/N; k=2*np.pi*np.fft.fftfreq(N,d=L/N); K1=2*np.pi/L
    theta=.35*np.cos(K1*X)+.20*np.sin(2*K1*X)
    thx=-.35*K1*np.sin(K1*X)+.40*K1*np.cos(2*K1*X)
    thxx=-.35*K1**2*np.cos(K1*X)-.80*K1**2*np.sin(2*K1*X)
    B=2*(.1*thx**2+.5*thxx); U=-2.4*B/2.8
    z=np.exp(eps**2*U+1j*theta); w=eps**2*B
    shape=.10*np.sin(K1*X)
    def dphi(T):return 2*shape*np.cos(2*T)
    def f(t,z,w):
        dz=-(.1+.5j)*eps**2*np.fft.ifft(k*k*np.fft.fft(z))+(-1.4j*(abs(z)**2-1)+(.5-.45j)*w+1j*eps**2*dphi(eps**2*t))*z
        dw=q*eps*np.fft.ifft(1j*k*np.fft.fft(w)).real-2.4*w-1.4*(abs(z)**2-1)*(1+w)
        return dz,dw
    end=Tf/eps**2; nt=math.ceil(end/dt); h=end/nt; minmod=float(abs(z).min())
    for n in range(nt):
        t=n*h; a0,b0=f(t,z,w);a1,b1=f(t+h/2,z+h*a0/2,w+h*b0/2);a2,b2=f(t+h/2,z+h*a1/2,w+h*b1/2);a3,b3=f(t+h,z+h*a2,w+h*b2)
        z+=h*(a0+2*a1+2*a2+a3)/6;w+=h*(b0+2*b1+2*b2+b3)/6
        minmod=min(minmod,float(abs(z).min()))
    # Cole-Hopf reference for finite-amplitude smooth forced KPZ.
    def ch(t,Y):return -nu*np.fft.ifft(k*k*np.fft.fft(Y)).real+(b/nu)*dphi(t)*Y
    Y=solve_ivp(ch,(0,Tf),np.exp(b*theta/nu),method='DOP853',rtol=2e-12,atol=2e-13).y[:,-1]
    target=nu/b*np.log(Y); phase=np.angle(z)
    return {'epsilon':eps,'N':N,'physical_dt':h,'rms_phase_error':float(np.sqrt(np.mean((phase-target)**2))), 'minimum_sampled_modulus':minmod,'max_log_amplitude':float(np.max(abs(np.log(abs(z))))),'max_reservoir_error':float(np.max(abs(w)))}
phase=[]
for ep in (1/3,1/5,1/9,1/17):
    coarse=phase_case(ep,32,.025); fine=phase_case(ep,64,.0125)
    phase.append({'coarse':coarse,'fine':fine,'rms_difference':abs(coarse['rms_phase_error']-fine['rms_phase_error'])})
    print('phase',ep, fine['rms_phase_error'],flush=True)
# Independent OU site noise in a 16-site ring. The OU skeleton is exact,
# with linear interpolation on its mesh. Polygon winding increments are counted.
J=16; q=15*np.pi/16; epq=np.exp(1j*q); gamma=1.; pump=2.4; sigma=2.5; damp=1.1
@njit
def drift(z,n,V):
    dz=np.empty(J,np.complex128);dn=np.empty(J,np.float64)
    for j in range(J):
        jp=(j+1)%J;jm=(j-1)%J;rho=abs(z[j])**2
        # covariant filter in carrier gauge and tight-binding kinetic energy
        hz=.5*(2*z[j]-epq*z[jp]-np.conj(epq)*z[jm]); fil=.1*(z[jp]+z[jm]-2*z[j]); mu=.5*(2-2*np.cos(q))+1.4+.45
        dz[j]=-1j*hz+fil+(.5*(n[j]-1)-1j*(rho+.45*n[j]+V[j]-mu))*z[j]
        dn[j]=pump-(1+rho)*n[j]
    return dz,dn
@njit
def winding(z):
    w=0.
    for j in range(J):
        p=np.conj(z[j])*z[(j+1)%J];w+=np.arctan2(p.imag,p.real)
    return int(np.rint(w/(2*np.pi)))
@njit
def path(xi,dt,stride,burn):
    z=np.ones(J,np.complex128)*np.sqrt(1.4);n=np.ones(J,np.float64);old=winding(z);up=0;down=0;hist=np.zeros(2*J+1,np.int64);minmass=1e100;minmod=1e100;multi=0
    h=dt*stride
    for i in range(0,len(xi)-stride,stride):
        v0=xi[i];v1=xi[i+stride];vm=(v0+v1)/2
        a,b=drift(z,n,v0);c,d=drift(z+h*a/2,n+h*b/2,vm);e,f=drift(z+h*c/2,n+h*d/2,vm);g,k=drift(z+h*e,n+h*f,v1)
        z+=h*(a+2*c+2*e+g)/6;n+=h*(b+2*d+2*f+k)/6
        w=winding(z)
        if (i+stride)*dt>burn+1e-9:
            diff=w-old
            if diff>0:up+=diff
            elif diff<0:down-=diff
            if abs(diff)>1:multi+=1
            hist[w+J]+=1;minmass=min(minmass,np.sum(np.abs(z)**2));minmod=min(minmod,np.min(np.abs(z)))
        old=w
    return up,down,multi,minmass,minmod,hist
rng=np.random.default_rng(20261202);dt=.005;end=400.;burn=100.;npaths=8;N=int(end/dt);fac=np.exp(-damp*dt);st=sigma*np.sqrt(1-fac**2);slips=[]
for j in range(npaths):
    xi=np.empty((N+1,J));xi[0]=rng.normal(0,sigma,J);innov=rng.normal(0,st,(N,J))
    for i in range(N):xi[i+1]=fac*xi[i]+innov[i]
    row={}
    for stride in (2,1):
        up,down,multi,mm,mz,hist=path(xi,dt,stride,burn)
        row[str(stride)]={'up':int(up),'down':int(down),'total':int(up+down),'multi_intervals':int(multi),'min_sampled_mass':float(mm),'min_sampled_modulus':float(mz),'winding_histogram':{str(i-J):int(x) for i,x in enumerate(hist) if x}}
    slips.append(row);print('slips',j,row['2']['total'],row['1']['total'],flush=True)
rates=np.array([r['1']['total']/(end-burn) for r in slips]); coarse=np.array([r['2']['total']/(end-burn) for r in slips]);
summary={'paths':npaths,'burn_in':burn,'counted_time_per_path':end-burn,'seed':20261202,'noise_sd':sigma,'noise_damping':damp,'fine_dt':dt,'coarse_dt':2*dt,'fine_rate_mean':float(rates.mean()),'coarse_rate_mean':float(coarse.mean()),'replicate_sample_sd':float(rates.std(ddof=1)),'replicate_se_descriptive_only':float(rates.std(ddof=1)/np.sqrt(npaths)), 'fine_total':int(sum(r['1']['total'] for r in slips)),'fine_up':int(sum(r['1']['up'] for r in slips)),'fine_down':int(sum(r['1']['down'] for r in slips)),'paired_rates':slips}
# Figure: separate axes / figure for each data type; no empirical certainty claim.
fig,ax=plt.subplots(figsize=(6.4,3.5));x=[r['fine']['epsilon'] for r in phase];y=[r['fine']['rms_phase_error'] for r in phase];ax.loglog(x,y,'o-',label='Full complex field');ax.loglog(x,np.array(x)*y[-1]/x[-1],'--',label='Slope one guide');ax.set(xlabel=r'$\varepsilon$',ylabel='Phase RMS error');ax.legend();fig.tight_layout();fig.savefig(root/'figures/v14_finite_phase.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.5));idx=np.arange(1,npaths+1);ax.plot(idx,coarse,'o-',label='dt = 0.01');ax.plot(idx,rates,'s--',label='dt = 0.005');ax.set(xlabel='Independent seeded trajectory',ylabel='Observed crossings / time');ax.legend();fig.tight_layout();fig.savefig(root/'figures/v14_slip_diagnostics.pdf');plt.close(fig)
res={'scope':'Symbolic identities exact; finite-time synthetic discretization diagnostics, not certified stationary intensity or continuum slip rate.', 'python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__,'quantum_finite_K_constant_example':4.4,'phase_normal_form':{'nu':'41/20','nonlinear':'-11/100'},'phase_diagnostics':phase,'slip_diagnostics':summary}
(root/'results/v14_verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
