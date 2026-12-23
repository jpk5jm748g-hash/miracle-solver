"""Finite-duration RF pulse design: exact root certificate, numerical FFT and public metadata audit."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import json,zipfile,io
import numpy as np
import scipy.constants as sc
from scipy.optimize import brentq
from scipy.signal import fftconvolve
import pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
R=Path(__file__).resolve().parents[1]; O=R/'verification/v14'
# cos Taylor degree 64, error next nonzero term (degree-65 Taylor remainder).
# cosh positive series, omitted tail bounded by a geometric series.
def sign_interval(x):
 terms=[x**(2*j)/factorial(2*j) for j in range(33)]
 c=sum(((-1)**j*t for j,t in enumerate(terms)),F(0));h=sum(terms,F(0));e=x**66/factorial(66);r=x*x/(67*68);assert r<1
 clo,chi=c-e,c+e;hlo,hhi=h,h+e/(1-r);assert clo>0
 return clo*hlo-1,chi*hhi-1
bl=F('4.7300407448627');bh=F('4.7300407448628');assert sign_interval(bl)[1]<0<sign_interval(bh)[0]
b=brentq(lambda x:np.cos(x)*np.cosh(x)-1,4.7,4.8,xtol=1e-14)
q=(np.cosh(b)-np.cos(b))/(np.sinh(b)-np.sin(b))
def beam(x):return np.cosh(b*x)-np.cos(b*x)-q*(np.sinh(b*x)-np.sin(b*x))
# Continuous normalized pulse, T=1; midpoint sampling with extensive zero padding.
N=8192;dt=1/N;tt=(np.arange(N)+.5)*dt;pad=N*16
profiles={'Rectangular':np.ones(N),'Sine':np.sin(np.pi*tt),'Clamped fourth-moment optimum':beam(tt)}
fft={};f=np.fft.fftshift(np.fft.fftfreq(pad,dt));df=f[1]-f[0]
for k,v in profiles.items():
 u=v/np.sqrt(np.sum(v*v)*dt);Fv=np.fft.fftshift(np.fft.fft(u,n=pad))*dt;p=abs(Fv)**2;p=p/(p.sum()*df);fft[k]=p
mom=[]
for k,p in fft.items():
 row={'pulse':k,'normalization':float(np.sum(p)*df)}
 for cut in (20,100,1000):
  sel=abs(f)<=cut;row[f'm2_cut_{cut}']=float(np.sum((2*np.pi*f[sel])**2*p[sel])*df);row[f'm4_cut_{cut}']=float(np.sum((2*np.pi*f[sel])**4*p[sel])*df)
 mom.append(row)
assert abs(mom[1]['m2_cut_1000']-np.pi**2)<.03
assert abs(mom[2]['m4_cut_1000']-b**4)<2
# Synthetic narrow two-Gaussian spectral measure; convolution identity check for sine.
base=.6*np.exp(-.5*((f+2)/.35)**2)/(.35*np.sqrt(2*np.pi))+.4*np.exp(-.5*((f-3)/.6)**2)/(.6*np.sqrt(2*np.pi));base/=base.sum()*df
# odd frequency grid for symmetric centered convolution
sel=abs(f)<=1000;ff=f[sel];sine=fft['Sine'][sel];base2=base[sel];co=fftconvolve(base2,sine,mode='same')*df
co/=co.sum()*df
var=lambda x,y: float(np.sum((x-np.sum(x*y)*df)**2*y)*df)
# finite cutoff approximation to the exact variance identity
variance=dict(base=var(ff,base2),sine=var(ff,sine/(sine.sum()*df)),convolution=var(ff,co));variance['difference']=variance['convolution']-variance['base']-variance['sine'];assert abs(variance['difference'])<.01
# metadata audit (processed, not shot-level)
z=zipfile.ZipFile(R/'data/CAM.116754_PublicDataSummary.zip');tab=[]
for res in ('526','445'):
 n=f'PublicDataSummary/Data/Spectroscopy/SpectroscopyBres{res}G_OverviewTable.txt';d=pd.read_csv(io.BytesIO(z.read(n)),sep='\t');tab.append(d)
d=pd.concat(tab,ignore_index=True);t=pd.to_numeric(d['t_rf(us)'],errors='coerce').to_numpy(float);a=pd.to_numeric(d['1/(k_na)'],errors='coerce').to_numpy(float);sel=np.isfinite(t)&(t>0);assert np.count_nonzero(sel)==268
near=sel&(abs(a)<=.2)
metadata=dict(records=int(sel.sum()),near_unitarity=int(near.sum()),duration_us_min=float(t[sel].min()),duration_us_median=float(np.median(t[sel])),duration_us_max=float(t[sel].max()),hypothetical_sine_rms_kHz_min=float((500/t[sel]).min()),hypothetical_sine_rms_kHz_median=float(np.median(500/t[sel])),hypothetical_sine_rms_kHz_max=float((500/t[sel]).max()),near_unitarity_sine_rms_kHz_median=float(np.median(500/t[near])),records_at_least_500us=int(np.sum(t[sel]>=500)))
m=38.9637064864*sc.atomic_mass;L=30e-6;rho=12e18;kn=(6*np.pi**2*rho)**(1/3);en=sc.hbar**2*kn*kn/(2*m);tc=2*np.pi*sc.hbar**2/m/sc.k*(rho/2.612375348685)**(2/3);T=500e-6;lag=100e-6
A=lambda x:(1-x)*np.cos(np.pi*x)+np.sin(np.pi*x)/np.pi
physical=dict(species='39K illustrative calibration',box_side_um=30,density_um3=12,N=int(round(rho*L**3)),kn_m1=kn,En_over_h_kHz=en/sc.h/1000,ideal_Tc_nK=tc*1e9,pulse_duration_us=T*1e6,sine_rms_kHz=1/(2*T)/1000,autocorrelation_100us=float(A(lag/T)),noise_amplification_100us=float(1/A(lag/T)),min_duration_for_Age0p9_at_100us=lag/brentq(lambda x:A(x)-.9,0,1)*1e6,ramsey_shots_per_phase_for_0p02_99pct_Hoeffding=int(np.ceil(np.log(2/.01)/(2*.02**2))),kick_momentum_over_hbar_um1=.2*kn/1e6,nominal_bare_recoil_kHz=.04*en/sc.h/1000)
out=dict(root_lower=str(bl),root_upper=str(bh),fourth_moment_coeff_interval=[str(bl**4),str(bh**4)],root_approx=b,numerical_moments=mom,synthetic_variance=variance,public_metadata=metadata,design=physical)
(O/'PULSE_DESIGN.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
fig,axs=plt.subplots(1,2,figsize=(7,3.1))
for name,v in profiles.items():axs[0].plot(tt,v/np.sqrt(np.sum(v*v)*dt),label=name,lw=1.4)
for name,p in fft.items():axs[1].semilogy(f,p,label=name,lw=1.2)
axs[0].set(xlabel='t/T',ylabel='Normalized envelope',xlim=(0,1));axs[1].set(xlabel='Frequency × T',ylabel='Normalized spectral kernel',xlim=(-8,8),ylim=(1e-8,2));axs[0].legend(fontsize=6);fig.tight_layout();fig.savefig(R/'figures/v14_pulse.pdf');plt.close(fig)
# Functional experimental blueprint. Physical controls and acceptance tests are separated.
fig,ax=plt.subplots(figsize=(8,4.1));ax.set(xlim=(0,10),ylim=(0,6));ax.axis('off')
blocks=[(0.15,4.1,2.6,1.25,'Prepare $^{39}$K bath\n3D box; density / T\nCalibrate $a_{BB},a_{IB}$'),(3.7,4.1,2.6,1.25,'Coherent impurity control\nRF I/Q envelope\nFeshbach field; $P$ kick'),(7.25,4.1,2.6,1.25,'Evolution\nRF / Ramsey / Bragg\nMatched spin reference'),(7.25,1.55,2.6,1.25,'Spin-resolved imaging\nAtom count / momentum\nLoss and phase calibration'),(3.7,1.55,2.6,1.25,'Joint inference\nPositive spectral measure\nPulse transfer function'),(.15,1.55,2.6,1.25,'Acceptance gates\nSum rules / finite-size\nPole vs peak; uncertainty')]
for x,y,w,h,txt in blocks:
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',fc='#eef4fa',ec='#335a80',lw=1.2));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=9)
for a,c in [((2.8,4.72),(3.65,4.72)),((6.35,4.72),(7.2,4.72)),((8.55,4.05),(8.55,2.85)),((7.2,2.17),(6.35,2.17)),((3.65,2.17),(2.8,2.17))]:ax.add_patch(FancyArrowPatch(a,c,arrowstyle='-|>',mutation_scale=13,color='#335a80',lw=1.3))
ax.text(5,.65,'All dimensions and pulse targets are illustrative; no fabricated hardware or experimental run.',ha='center',fontsize=8,color='#555555');fig.tight_layout();fig.savefig(R/'figures/v14_experiment_blueprint.pdf');plt.close(fig)
