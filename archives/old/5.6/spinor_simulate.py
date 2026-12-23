#!/usr/bin/env python3
"""Full nonlinear spinor+reservoir pseudospectral collocation validation.
Odd (antiperiodic) base, even transverse polarization, engineered dichroic loss.
Collocation results are empirical numerical checks, not continuum PDE certification.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
N=48;L=16.;D=.5;g=1.;gr=.45;ga=1.;gaR=1.;R=1.;P=2.4;eta=.4
rho=1.4;n0=1.;q=2*np.pi*6.5/L;shift=np.pi/L
mu=D*q*q+g*rho+gr*n0
x=L*np.arange(N)/N
kk=2*np.pi*np.fft.fftfreq(N,d=L/N)
Kh=D*(kk+q)**2
Kt=D*(kk+q+shift)**2
h0=np.sqrt(rho)*(1+.002*np.cos(2*np.pi*x/L)+.001j*np.sin(4*np.pi*x/L))
t0=.015*(1+.2*np.cos(2*np.pi*x/L)).astype(complex)
ninit=n0+.003*np.cos(2*np.pi*x/L)
y0=np.concatenate([h0,t0,ninit.astype(complex)])
def rhs(t,y):
    h=y[:N];b=y[N:2*N];n=y[2*N:].real
    den=abs(h)**2+abs(b)**2
    V=g*den+gr*n-mu
    gain=.5*(R*n-ga)
    H=np.fft.ifft(Kh*np.fft.fft(h))
    B=np.fft.ifft(Kt*np.fft.fft(b))
    hd=-1j*(H+V*h)+gain*h
    bd=-1j*(B+V*b)+(gain-eta/2)*b
    nd=P-(gaR+R*den)*n
    return np.concatenate([hd,bd,nd.astype(complex)])
times=np.linspace(0,40,101)
sol=solve_ivp(rhs,[0,40],y0,t_eval=times,method='DOP853',rtol=2e-9,atol=2e-11,max_step=.12)
assert sol.success,sol.message
normb=[];deviation=[];normn=[];mindensity=[]
for y in sol.y.T:
    h=y[:N];b=y[N:2*N];n=y[2*N:].real
    ph=np.angle(np.mean(h))
    normb.append(np.sqrt(np.mean(abs(b)**2)))
    deviation.append(np.sqrt(np.mean(abs(h*np.exp(-1j*ph)-np.sqrt(rho))**2)))
    normn.append(np.sqrt(np.mean(abs(n-n0)**2)))
    mindensity.append(float(np.min(abs(h)**2)))
normb=np.array(normb);deviation=np.array(deviation);normn=np.array(normn)
fit=np.polyfit(times[0:61],np.log(normb[0:61]),1)
# Record the numerical minimum for this trajectory; it is not a rigorous lower bound for all perturbations.
records={'grid_points':N,'time_horizon':40,'max_step':.12,'odd_winding':6.5,'eta':eta,
         'theoretical_transverse_linear_rate':-eta/2,'nonlinear_transverse_log_fit_t0_to24':float(fit[0]),
         'initial_transverse_norm':float(normb[0]),'final_transverse_norm':float(normb[-1]),
         'initial_longitudinal_deviation':float(deviation[0]),'final_longitudinal_deviation':float(deviation[-1]),
         'initial_reservoir_deviation':float(normn[0]),'final_reservoir_deviation':float(normn[-1]),
         'min_longitudinal_component_density_over_recorded_samples':float(min(mindensity)),
         'integration_success':bool(sol.success),'solver_nfev':int(sol.nfev)}
(root/'results'/'nonlinear_spinor_check.json').write_text(json.dumps(records,indent=2)+'\n')
fig, ax=plt.subplots(figsize=(6.5,3.5))
ax.semilogy(times,normb,label='Transverse norm, nonlinear spinor')
ax.semilogy(times,normb[0]*np.exp(-eta*times/2),'--',label=r'Linear $e^{-\eta t/2}$ reference')
ax.semilogy(times,deviation,label='Longitudinal deviation (phase aligned)')
ax.semilogy(times,normn,label='Reservoir deviation')
ax.set_xlabel('Dimensionless time');ax.set_ylabel('L2 RMS amplitude');ax.grid(alpha=.25)
ax.legend(fontsize=7,loc='upper right');fig.tight_layout()
fig.savefig(root/'figures'/'spinor_nonlinear.pdf')
plt.close(fig)
print(json.dumps(records,indent=2))
