#!/usr/bin/env python3
"""V3 direct nonlinear Fourier-collocation checks of continuum-regularized twisted spinor model.
Finite grids are independent numerical illustrations, NOT proof of the infinite-PDE theorem.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
L=16.;D=.5;g=1.;gr=.45;ga=1.;gaR=1.;R=1.;P=2.4;rho=1.4;n0=1.
G=2.4;eta=.4;kap=.1;winding=7.5
q=2*np.pi*winding/L;shift=np.pi/L
mu=D*q*q+g*rho+gr*n0


def Mlong(kv,qv,kappa):
    c=2*D*qv*kv;delta=kappa*kv**2
    return np.array([[-delta-1j*c,2*D*rho*kv*kv,R*rho],
                     [-(g+D*kv*kv/(2*rho)),-delta-1j*c,-gr],
                     [-ga,0,-G]],complex)

j=np.arange(1,41)
k=2*np.pi*j/L
max_undamped=np.array([np.max(np.linalg.eigvals(Mlong(v,q,0)).real) for v in k])
max_damped=np.array([np.max(np.linalg.eigvals(Mlong(v,q,kap)).real) for v in k])
fig,ax=plt.subplots(figsize=(7.2,3.7))
ax.plot(j,max_undamped,label='Unfiltered reservoir model ($\\kappa=0$)',lw=1.8)
ax.plot(j,max_damped,label='Lindblad momentum-filtered model ($\\kappa=0.1$)',lw=1.8)
ax.axhline(0,color='gray',lw=.8,ls=':')
ax.axhline(-.04,color='black',lw=.9,ls='--',label='Certified gap: $-1/25$')
ax.axvspan(13.5,40.5,alpha=.07,label='High modes: Gershgorin proof')
ax.set_xlim(1,40);ax.set_xlabel('Fourier index $|j|$');ax.set_ylabel('Largest longitudinal Re($\\lambda$)')
ax.legend(fontsize=7);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(root/'figures'/'continuum_mode_certificate.pdf');plt.close(fig)


def integrate(N):
    x=L*np.arange(N)/N
    kk=2*np.pi*np.fft.fftfreq(N,d=L/N)
    kh=D*(kk+q)**2
    kt=D*(kk+q+shift)**2
    dkh=kap*kk**2
    dkt=kap*(kk+shift)**2
    amp=np.sqrt(rho)
    # identical physical initial fields for N=48 and N=64.
    hinit=amp*(1+.003*np.cos(2*np.pi*x/L)+.002j*np.sin(2*np.pi*x/L))
    tinit=.012*(1+.3*np.cos(4*np.pi*x/L))*np.exp(1j*2*np.pi*x/L)
    ninit=n0+.004*np.cos(2*np.pi*x/L)
    y0=np.r_[hinit,tinit,ninit.astype(complex)]
    def rhs(t,y):
        h=y[:N];v=y[N:2*N];n=y[2*N:].real
        den=abs(h)**2+abs(v)**2
        potential=g*den+gr*n-mu
        gain=.5*(R*n-ga)
        hamiltonian_h=np.fft.ifft(kh*np.fft.fft(h))
        hamiltonian_t=np.fft.ifft(kt*np.fft.fft(v))
        damping_h=np.fft.ifft(dkh*np.fft.fft(h))
        damping_t=np.fft.ifft(dkt*np.fft.fft(v))
        hd=-1j*(hamiltonian_h+potential*h)+gain*h-damping_h
        vd=-1j*(hamiltonian_t+potential*v)+(gain-eta/2)*v-damping_t
        nd=P-(gaR+R*den)*n
        return np.r_[hd,vd,nd.astype(complex)]
    tt=np.linspace(0,50,126)
    sol=solve_ivp(rhs,[0,tt[-1]],y0,method='DOP853',t_eval=tt,rtol=6e-10,atol=4e-12,max_step=.08)
    assert sol.success,sol.message
    trace=[];mindens=1e10
    for yy in sol.y.T:
        hh=yy[:N];vv=yy[N:2*N];nn=yy[2*N:].real
        phase=np.angle(np.mean(hh))
        longitudinal=np.sqrt(np.mean(abs(hh*np.exp(-1j*phase)-amp)**2))
        transverse=np.sqrt(np.mean(abs(vv)**2))
        reservoir=np.sqrt(np.mean((nn-n0)**2))
        mindens=min(mindens,np.min(abs(hh)**2))
        trace.append([longitudinal,transverse,reservoir])
    return {'N':N,'t':tt,'traces':np.array(trace),'mindensity':float(mindens),'nfev':sol.nfev,
            'final_deviation':trace[-1], 'initial_deviation':trace[0]}

case48=integrate(48);case64=integrate(64)
fig,ax=plt.subplots(figsize=(7.2,3.8))
for ix,label in enumerate(['Longitudinal field','Orthogonal polarization','Reservoir']):
    ax.semilogy(case64['t'],case64['traces'][:,ix],label=label+' (N=64)',lw=1.6)
    ax.semilogy(case48['t'],case48['traces'][:,ix],'--',lw=.9,alpha=.7)
ax.set_xlabel('Dimensionless time');ax.set_ylabel('RMS deviation in co-rotating coordinates')
ax.set_title('Odd exchange winding $7.5$; $\\kappa=0.1$, $\\eta=0.4$')
ax.grid(alpha=.2);ax.legend(fontsize=7);fig.tight_layout()
fig.savefig(root/'figures'/'continuum_nonlinear_validation.pdf');plt.close(fig)
relative=np.max(np.abs(case48['traces']-case64['traces'])/(1e-8+np.maximum(case64['traces'],1e-8)))
records={
 'parameters':{'L':L,'D':D,'g':g,'gR':gr,'R':R,'gamma':ga,'gammaR':gaR,'P':P,'rho0':rho,'Gamma':G,'kappa':kap,'eta':eta,'odd_winding':winding},
 'numerical_eigenspectrum':{'max_re_original_1_to40':float(np.max(max_undamped)),'original_unstable_mode_index':int(j[np.argmax(max_undamped)]),
                            'max_re_regularized_1_to40':float(np.max(max_damped)),'regularized_slowest_mode_index':int(j[np.argmax(max_damped)]),
                            'all_mode_analytic_gap_certified_separately':'1/25'},
 'nonlinear_collocation':{
   'N48':{key:case48[key] for key in ['mindensity','nfev','initial_deviation','final_deviation']},
   'N64':{key:case64[key] for key in ['mindensity','nfev','initial_deviation','final_deviation']},
   'max_relative_trace_difference_N48_vs_N64':float(relative),
   'time_horizon':50,'sampled_times':len(case48['t']),'rtol':6e-10,'atol':4e-12},
 'scope':'Spectral ODE numerical checks and collocation convergence. Infinite-mode proof is interval/Routh + Gershgorin + semilinear stability theorem, not these plots.'
}
def convert(obj):
    if isinstance(obj,(np.floating,np.integer)): return obj.item()
    if isinstance(obj,np.ndarray): return obj.tolist()
    raise TypeError(type(obj))
(root/'results'/'continuum_nonlinear_validation.json').write_text(json.dumps(records,default=convert,indent=2)+'\n')
print(json.dumps(records,default=convert,indent=2))
