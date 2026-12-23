#!/usr/bin/env python3
"""R09 common-bus five delayed replicas. Exact linear superposition; numerical harmonic transfer."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from r08_channelizer import *
from scipy.linalg import eig
B=F('.08')
# build actual connected network. x=(voltages of r_j,b_j,bus, R*i_r,R*i_p,R*i_series, v_seriescap)
fr=np.array([float(row['fr_GHz'])*1e9 for row in rows]);w0=2*np.pi*fr;bw=2*np.pi*float(B)*1e9;gg=float(g);rr=50.;Cp=np.array([float(row['Cport_fF'])*1e-15 for row in rows]);Cr=np.array([float(row['Cground_pF'])*1e-12+float(row['Cqr_fF'])*1e-15 for row in rows]);Ls=np.full(12,rr*gg/bw);Cs=1/(w0*w0*Ls);Cf=np.full(12,gg/(rr*bw));Lf=1/(w0*w0*Cf)
# bus algebra Vbus=2 Vin + R sum i_series; no fictitious bus C. current oriented branch to bus.
C=np.block([[np.diag(Cr+Cp),-np.diag(Cp)],[-np.diag(Cp),np.diag(Cf+Cp)]]);Ci=np.linalg.inv(C);A=np.zeros((72,72));A[:24,24:60]=-Ci@np.block([[np.eye(12),np.zeros((12,24))],[np.zeros((12,12)),np.eye(12),np.eye(12)]])/rr;A[36:48,12:24]=np.diag(rr/Lf);A[48:60,12:24]=np.diag(rr/Ls);A[48:60,48:60]=-np.outer(rr/Ls,np.ones(12));A[48:60,60:72]=-np.diag(rr/Ls);A[60:72,48:60]=np.diag(1/(rr*Cs));source=np.zeros(72);source[48:60]=-2*rr/Ls;source*=1e-9;A*=1e-9
# All-word continuous-time energy proxy envelope; positive-frequency modal interpolation and negative-mode triangle bound.
words=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;chi=1.4880952380952384e6;T=600.;tail=159.155;freq=fr;w=2*np.pi*freq*1e-9;amps=np.sqrt(freq/6.5e9);outvec=np.zeros(72);outvec[48:60]=1;means=np.zeros((4096,12),complex);peaks=[];samplepeaks=[];slow=1.;maxres=0.;end=[]
def integ(s,t):return np.where(abs(s)<1e-13,t,np.expm1(s*t)/np.where(abs(s)<1e-13,1,s))
J=integ(1j*(w[None,:]-w[:,None]),T);gram=J/T;e,U=np.linalg.eigh(gram);W=U@np.diag(1/np.sqrt(e))@U.conj().T
# Carrier spacings are 100 MHz; all carrier phase factors coincide at each 10 ns shift.
K=5; shifts=np.arange(K)*10.;Tnew=T+shifts[-1];flux=float(json.load(open(P/'r08_common_600.json'))['incident_flux']);ends=[];late=[];maxres=0.;means=np.zeros((4096,12),complex)
for i,z in enumerate(words):
 Lr=1/((Cr+Cp)*(2*np.pi*(fr+z*chi))**2);A[24:36,:12]=np.diag(rr/Lr)*1e-9;ev,V=eig(A);Vi=np.linalg.inv(V);assert ev.real.max()<0;maxres=max(maxres,float(np.linalg.norm(A@V-V*ev)))
 Y=V@((Vi@source)[:,None]/(1j*w[None,:]-ev[:,None]));o=(outvec@Y+1)*amps;initial=-(Vi@Y)@amps;ot=(outvec@V)*initial
 on=J@o+integ(ev[None,:]-1j*w[:,None],T)@ot
 q=initial*np.exp(ev*T)+(Vi@Y)@(amps*np.exp(1j*w*T));post=(outvec@V)*q
 means[i]=(on+sum(np.exp(-1j*w*T)*(integ(ev[None,:]-1j*w[:,None],Tnew-T-d)@post) for d in shifts)/K)/np.sqrt(Tnew)
 # A decaying triangle bound for original pulse after old tail end; all subsequent times bounded.
 scale=np.r_[np.sqrt((Cr+Cp)*rr/2*6.5e9/fr),np.sqrt(Lr/(2*rr)*6.5e9/fr)];inds=np.r_[np.arange(12),np.arange(24,36)];Coff=V[inds]*scale[:,None]*q[None,:]
 term=np.sqrt(abs(Coff[:12])**2+abs(Coff[12:])**2);late.append(flux*np.max((term@np.exp(ev.real*tail))**2))
 end=sum(((-1.)**j)*Coff@np.exp(ev*(tail+shifts[-1]-d)) for j,d in enumerate(shifts))/K;ends.append(flux*np.max(abs(end[:12])**2+abs(end[12:])**2))
 if i%1024==0:print('word',i,flush=True)
M=means*np.sqrt(flux*1e-9);ph=[]
for j in range(12):
 ix=np.flatnonzero(words[:,j]==-1);ph.append(np.angle(np.mean(M[ix+(1<<j),j]-M[ix,j])))
H=(M*np.exp(-1j*np.array(ph))).real;np.save(P/'r09_integer_codebook.npy',np.rint(H*1e6).astype(np.int64));np.savez_compressed(P/'r09_common_codebook.npz',means=means,phases=ph,words=words,flux=flux)
# Input envelope squared area = plateau + twice ten ns times sum (j/K)^2.
effective_ns=600.-shifts[-1]+20*sum((j/K)**2 for j in range(1,K));res=dict(pulse_ns=Tnew,tail_ns=tail,words=len(words),copies=K,shifts_ns=shifts.tolist(),incident_flux=flux,late_original_proxy_envelope=max(late),new_end_proxy=max(ends),energy_proxy_bound_nominal=max(8,max(late)),incident_energy_48_J=4*flux*h*sum(fr)*effective_ns*1e-9,max_eigen_residual=maxres,scope='Numerical harmonic means; convexity transfers R08 numerical energy bound, with late-time decaying triangle envelope. No actual quantum receiver membership.')
(P/'r09_common.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
