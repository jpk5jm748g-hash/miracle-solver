#!/usr/bin/env python3
"""Deterministic reproducibility suite for an open-dissipative polariton ring.
Results are dimensionless illustrative model predictions, not experimental fits.
Requires numpy, scipy, matplotlib.
"""
import json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=pathlib.Path(__file__).resolve().parent
FIG=ROOT/'figures'; OUT=ROOT/'results'
FIG.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)
PAR=dict(D=0.5,g=1.,gR=0.45,gamma=1.,gammaR=1.,R=1.,P=2.4,L=16.)
D,g,gR,gamma,gammaR,R,P,L=(PAR[x] for x in ('D','g','gR','gamma','gammaR','R','P','L'))
Pth=gamma*gammaR/R; rho=(P-Pth)/gamma; nr=gamma/R; Gamma=gammaR+R*rho; A=R*gamma*rho

def thresholds(j):
    k=2*np.pi*j/L
    B=D*k*k*(D*k*k+2*g*rho)
    C=2*D*gR*gamma*rho*k*k
    S=B-C/Gamma
    return (np.sqrt(S)/(2*D*abs(k))*(1+A*Gamma/C) if S>0 else np.nan)

def linmat(m,j):
    q=2*np.pi*m/L; k=2*np.pi*j/L; c=2*D*q*k
    return np.array([[-1j*c,2*D*rho*k*k,R*rho],[-(g+D*k*k/(2*rho)),-1j*c,-gR],[-gamma,0,-Gamma]], complex)

# Exact modewise boundary and eigenspectrum
jarr=np.arange(1,100); qc=np.array([thresholds(j) for j in jarr]); jmin=int(jarr[np.argmin(qc)]); qminimum=float(np.min(qc)); mcrit=qminimum*L/(2*np.pi)
ms=np.arange(0.,10.001,.1); spectral=[]
for m in ms:
    spectral.append(max(np.max(np.linalg.eigvals(linmat(m,int(j))).real) for j in range(1,49)))
spectral=np.array(spectral)
fig,axs=plt.subplots(1,2,figsize=(10,3.8))
axs[0].plot(jarr[:28],qc[:28], marker='.',ms=5)
axs[0].axhline(qminimum,color='k',ls=':',lw=.9)
axs[0].set(xlabel='Fourier mode j',ylabel='critical flow wave number q',title='Exact modewise winding boundary',ylim=(0,14))
axs[1].plot(ms,spectral)
axs[1].axhline(0,color='k',lw=.8)
axs[1].axvline(mcrit,color='k',ls=':',lw=.8)
axs[1].set(xlabel='winding number m (continuous scan)',ylabel='largest Re(lambda), j = 1..48',title='Spectral crossing (nonzero modes)')
fig.tight_layout(); fig.savefig(FIG/'ring_stability.pdf'); plt.close(fig)

# Direct nonlinear Fourier pseudospectral RK4 verification in winding frames
N=96; xx=L*np.arange(N)/N; kk=2*np.pi*np.fft.fftfreq(N,d=L/N)
def nonlinear_test(m,j=8,T=80.,dt=.003,eps=1e-4):
    q=2*np.pi*m/L; mu=D*q*q+g*rho+gR*nr
    M=linmat(m,j); eig,vec=np.linalg.eig(M)
    idx=np.argmax(eig.real); lam=eig[idx]; v=vec[:,idx]; v=v/max(np.max(np.abs(v)),1e-12)
    delta=2*eps*np.real(v[:,None]*np.exp(1j*(2*np.pi*j/L)*xx)[None,:])
    f=np.sqrt(rho+delta[0])*np.exp(1j*delta[1]); n=nr+delta[2]
    init=abs(np.fft.fft(np.abs(f)**2-rho)[j]/N)
    def rhs(ff,nn):
        lap=np.fft.ifft(-((kk+q)**2)*np.fft.fft(ff))
        df=1j*D*lap+(-1j*(g*np.abs(ff)**2+gR*nn-mu)+(R*nn-gamma)/2)*ff
        dn=P-(gammaR+R*np.abs(ff)**2)*nn
        return df,dn
    nsteps=int(round(T/dt)); period=max(1,nsteps//200)
    times=[0.]; modes=[init]
    for it in range(nsteps):
        a1,b1=rhs(f,n)
        a2,b2=rhs(f+dt*a1/2,n+dt*b1/2)
        a3,b3=rhs(f+dt*a2/2,n+dt*b2/2)
        a4,b4=rhs(f+dt*a3,n+dt*b3)
        f=f+dt*(a1+2*a2+2*a3+a4)/6
        n=n+dt*(b1+2*b2+2*b3+b4)/6
        if (it+1)%period==0 or it==nsteps-1:
            times.append((it+1)*dt)
            modes.append(abs(np.fft.fft(np.abs(f)**2-rho)[j]/N))
    times=np.array(times); modes=np.array(modes)
    target=init*np.exp(lam.real*times)
    mask=(times<=50.)&(times>=5.)
    fitted=float(np.polyfit(times[mask],np.log(modes[mask]),1)[0])
    return dict(m=m,j=j,lambda_real=float(lam.real),lambda_imag=float(lam.imag),fitted_rate=fitted,relative_error=float(abs(fitted-lam.real)/max(1e-8,abs(lam.real))),time=times.tolist(),amplitude=modes.tolist(),linear_pred=target.tolist())
results_flow=[nonlinear_test(7),nonlinear_test(8)]
fig,ax=plt.subplots(figsize=(6.2,4.2))
for rs in results_flow:
    t=np.array(rs['time']); a=np.array(rs['amplitude']); pred=np.array(rs['linear_pred']); m=rs['m']
    ax.plot(t,np.log(a/a[0]),label=f'nonlinear PDE, m={m}')
    ax.plot(t,np.log(pred/pred[0]),'--',lw=1.2,label=f'linear theorem, m={m}')
ax.set(xlabel='dimensionless time',ylabel='log |density Fourier mode / initial|',title='Direct pseudospectral integration: j=8')
ax.legend(fontsize=8); fig.tight_layout();fig.savefig(FIG/'nonlinear_ring_validation.pdf');plt.close(fig)

# Exact phase-only EW stationary Gaussian increments (Brownian bridge)
nu=2*D*(Gamma*g-gamma*gR)/(R*gamma); sigma=.8
Ngrid=128; dx=L/Ngrid; x=np.arange(Ngrid//2+1)*dx
pred=np.exp(-(sigma/(2*nu))*x*(1-x/L))
rng=np.random.default_rng(20261120); ntr=20000
increment=np.sqrt(sigma/nu*dx)*rng.standard_normal((ntr,Ngrid))
increment-=increment.mean(axis=1,keepdims=True)
phase=np.column_stack([np.zeros(ntr),np.cumsum(increment,axis=1)])
mc=np.abs(np.exp(1j*phase[:,:len(x)]).mean(axis=0))
rmse=float(np.sqrt(np.mean((mc-pred)**2)))
fig,ax=plt.subplots(figsize=(6.2,4))
ax.plot(x,pred,label='exact ring Gaussian coherence')
ax.plot(x[::3],mc[::3],'.',ms=5,label=f'20,000 Gaussian samples, RMSE {rmse:.4f}')
ax.set(xlabel='separation x along ring',ylabel='|g^(1)(x)|',title='Phase-only coherence: linear Gaussian sector',ylim=(0,1.05))
ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'coherence.pdf');plt.close(fig)

# Exactly normalized saturable Lindblad birth-death steady populations
def fock(z,ns=20.,nmax=240):
    p=np.zeros(nmax+1);p[0]=1.
    for n in range(nmax): p[n+1]=p[n]*z/(1+n/ns)
    p=p/p.sum(); n=np.arange(nmax+1);mn=float(n@p)
    g2=float((n*(n-1))@p/mn**2)
    residual=np.zeros(nmax+1)
    for i in range(nmax+1):
        birth=z*(i+1)/(1+i/ns)
        death=i
        residual[i]-=(birth+death)*p[i]
        if i<nmax:residual[i+1]+=birth*p[i]
        if i>0:residual[i-1]+=death*p[i]
    return mn,g2,float(np.sum(np.abs(residual))),float(p[-1])
zarr=np.linspace(.08,3,100); fockresults=np.array([fock(z) for z in zarr]);
fig,axs=plt.subplots(1,2,figsize=(10,3.8))
axs[0].plot(zarr,fockresults[:,0]);axs[0].axvline(1,ls=':',color='k')
axs[0].set(xlabel='gain/loss ratio z',ylabel='mean polariton number',title='Exact finite-mode quantum stationary state')
axs[1].plot(zarr,fockresults[:,1]);axs[1].axvline(1,ls=':',color='k')
axs[1].set(xlabel='gain/loss ratio z',ylabel='normally ordered g^(2)(0)',title='Quantum intensity statistics (n_s=20)')
fig.tight_layout();fig.savefig(FIG/'quantum_statistics.pdf');plt.close(fig)

# T^3 quasiperiodic reservoir susceptibility and nonlinear check
omegas=np.array([.3*np.sqrt(2),.4*np.sqrt(3),.5*np.sqrt(5)])
eps=.03
A2=np.array([[0,R*rho],[-gamma,-Gamma]])
b=np.array([0.,1.]); H=np.array([np.linalg.solve(1j*w*np.eye(2)-A2,b) for w in omegas])

def forcing(t):return P+eps*np.cos(omegas*t).sum()
def homog(t,y):
    rr,nn=y
    return [(R*nn-gamma)*rr,forcing(t)-(gammaR+R*rr)*nn]
tgrid=np.linspace(80,140,600)
sol=solve_ivp(homog,(0,140),[rho,nr],t_eval=tgrid,rtol=2e-10,atol=2e-12)
lin=np.array([rho,nr])[:,None]+eps*np.real(np.sum(H[:,:,None]*np.exp(1j*omegas[:,None]*tgrid[None,:])[:,None,:],axis=0))
t3max=float(np.max(abs(sol.y-lin)))
fig,ax=plt.subplots(figsize=(8,3.7))
ax.plot(tgrid,sol.y[0]-rho,label='nonlinear density response')
ax.plot(tgrid,lin[0]-rho,'--',label='T3 linear susceptibility',lw=1.0)
ax.set(xlabel='dimensionless time',ylabel='density deviation',title='Three rationally independent pump phases')
ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'t3_response.pdf');plt.close(fig)

# Engineered common-bath phase synchronization full complex amplitude simulation
alpha=1.2; beta=1.; K=.3
def synchronization(delta_w):
    def fun(t,v):
        z=v[:2]+1j*v[2:]
        w=np.array([0.,delta_w]);
        dz=(alpha-beta*np.abs(z)**2-1j*w)*z+K*(z[::-1]-z)
        return np.r_[dz.real,dz.imag]
    tt=np.linspace(0,75,1700)
    initial=np.array([1.,np.cos(.15),0.,np.sin(.15)])
    sol=solve_ivp(fun,(0,75),initial,t_eval=tt,rtol=1e-9,atol=1e-11)
    z=sol.y[:2]+1j*sol.y[2:]
    phi=np.unwrap(np.angle(z[1])-np.angle(z[0]))
    return tt,phi,np.abs(z)
fig,ax=plt.subplots(figsize=(6.4,3.7))
for dw in [.36,.72]:
    t,ph,amp=synchronization(dw)
    ax.plot(t,ph,label=f'detuning {dw:.2f} ({"locked" if dw<2*K else "slipping"})')
ax.axhline(-np.arcsin(.36/(2*K)),ls=':',color='k',lw=.8)
ax.set(xlabel='dimensionless time',ylabel='unwrapped relative phase',title='Exact two-oscillator synchronization boundary')
ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'synchronization.pdf');plt.close(fig)

summary={
    'parameter_set':PAR,'threshold':Pth,'steady_rho':rho,'steady_reservoir':nr,'Gamma':Gamma,
    'vortex_critical_q':qminimum,'critical_mode_j':jmin,'critical_winding_m_real':mcrit,
    'periodic_stable_m7':bool(2*np.pi*7/L<qminimum),'periodic_unstable_m8':bool(2*np.pi*8/L>qminimum),
    'mobius_odd_channel_stable_m6p5':bool(2*np.pi*6.5/L<qminimum),
    'mobius_odd_channel_unstable_m7p5':bool(2*np.pi*7.5/L>qminimum),
    'nonlinear_verification':[ {k:v for k,v in r.items() if k not in ('time','amplitude','linear_pred')} for r in results_flow],
    'phase_diffusion_nu':nu,'phase_noise_sigma_assumed':sigma,'phase_coherence_length':2*nu/sigma,'phase_gaussian_rmse':rmse,
    'fock_z_0p2':fock(.2),'fock_z_1':fock(1.),'fock_z_3':fock(3.),'max_master_truncation_residual':float(np.max(fockresults[:,2])),'max_master_cutoff_population':float(np.max(fockresults[:,3])),
    't3_pump_amplitude_each':eps,'t3_angular_frequencies':omegas.tolist(),'t3_max_density_reservoir_abs_error':t3max,
    'phase_lock_threshold_detuning':2*K
}
with open(OUT/'numeric_results.json','w') as fh: json.dump(summary,fh,indent=2)
print(json.dumps(summary,indent=2))

# Exact quantum regression for normally ordered temporal intensity g^(2)(tau)
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

def g2_time(z, ns=20., nmax=180, tmax=8., ntime=150):
    nn=np.arange(nmax+1)
    population=np.zeros(nmax+1); population[0]=1.
    for idx in range(nmax): population[idx+1]=population[idx]*z/(1+idx/ns)
    population/=population.sum()
    mean=nn@population
    births=z*(nn[:-1]+1)/(1+nn[:-1]/ns)
    deaths=nn[1:]
    diag=np.zeros(nmax+1); diag[:-1]-=births;diag[1:]-=deaths
    Q=diags([births,deaths,diag],offsets=[-1,1,0],format='csr')
    v=(nn[1:]*population[1:]); initial=np.zeros(nmax+1); initial[:-1]=v
    tt=np.linspace(0,tmax,ntime)
    propagated=expm_multiply(Q,initial,start=0,stop=tmax,num=ntime,endpoint=True)
    return tt,(propagated@nn)/(mean**2)
fig,ax=plt.subplots(figsize=(6,3.8))
for z in [.2,1.,3.]:
    t,cor=g2_time(z)
    ax.plot(t,cor,label=f'z={z:g}, g2(0)={cor[0]:.3f}')
ax.axhline(1,color='k',ls=':',lw=.7)
ax.set(xlabel='delay tau (loss lifetime units)',ylabel='g^(2)(tau)',title='Quantum regression: exact birth-death generator')
ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'quantum_g2_temporal.pdf');plt.close(fig)
