#!/usr/bin/env python3
"""Passive 12-channel common-bus filter construction. Exact rational stopband bounds and nominal all-word receiver."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from r08_channelizer import *
from scipy.linalg import eig
from scipy.spatial.distance import cdist
from scipy.special import ndtr
# independent terminal conductance reference and common bus worst-case bound at arbitrary other passive shunts
B=F('.08'); tol=(F('.995'),F('1.005')); Qc=F('86.819e-15')
def div(a,b):
 assert b[0]*b[1]>0
 return mul(a,(1/b[1],1/b[0]))
def omega(fr):return mul((2*pi_lo*10**9,2*pi_hi*10**9),fr)
def comp(row,key,scale):return mul((F(row[key])*F(scale),)*2,tol)
def bounds_x(f,fc):
 fc=mul((fc,fc),(F('.999'),F('1.001')));return div(add(f,neg(div(sq(fc),f))),mul((B,B),tol))
def bsh_d(f,row,loaded):
 w=omega(f);Cp=comp(row,'Cport_fF','1e-15');cc=comp(row,'Cqr_fF','1e-15');cg=comp(row,'Cground_pF','1e-12');L=comp(row,'Lr_nH','1e-9'); wc=mul(w,Cp);gx=mul((g,g),bounds_x(f,F(row['fr_GHz'])));b=add(div(gx,(R,R)),wc);beta=wc
 if loaded:
  br=add(mul(w,add(add(cg,cc),Cp)),neg(div((F(1),F(1)),mul(w,L))));assert br[1]<0
  b=add(b,neg(div(sq(wc),br)));beta=div(mul(wc,mul(w,cc)),br)
 D=add((F(1),F(1)),neg(mul(mul((R,R),gx),b)));assert D[0]*D[1]>0
 return beta,D
# sum norms squared at qubit ports, all component tolerances and trim. Segment to avoid overestimation.
def purcell(lo,hi,step):
 maxv=F(0);cnt=0
 while lo<hi:
  f=(lo,min(lo+step,hi));v=F(0)
  for row in rows:
   beta,D=bsh_d(f,row,True);v+=R*sq(div(beta,D))[1]/(Qc*tol[0]);
  maxv=max(maxv,v);lo=f[1];cnt+=1
 return float(maxv),cnt
# spectral hazards from R07 finite table, exact conservative ratio to nominal bare calibrated bath.
rates={};ratio=F(0)
for a in spec:
 i=int(a['tone']);row=rows[i-1];f0=F(row['fr_GHz']);f=F(a['f_GHz']);Cp=F(row['Cport_fF'])*F('1e-15');fl=(f-F('.001'),f+F('.001'));beta,D=bsh_d(fl,row,False);w0=omega((f0,f0));wcp0=mul(w0,(Cp,Cp));ref=R*sq(wcp0)[0]/(1+sq(mul((R,R),wcp0))[1]);r=R*sq(div(beta,D))[1]/ref;ratio=max(ratio,r);key=(i,int(a['N']),int(a['source']));rates[key]=rates.get(key,F(0))+2*pi_hi*8*10**6*(F(a['weight'])+F('1e-10'))*r
stop,nsegments=purcell(F('4.90'),F('5.10'),F('.001'));gate,nseg2=purcell(F('4.99'),F('5.01'),F('.001'));print('stopband',stop,gate,'spectral',float(max(rates.values())),flush=True)
# build actual connected network. x=(voltages of r_j,b_j,bus, R*i_r,R*i_p,R*i_series, v_seriescap)
fr=np.array([float(row['fr_GHz'])*1e9 for row in rows]);w0=2*np.pi*fr;bw=2*np.pi*float(B)*1e9;gg=float(g);rr=50.;Cp=np.array([float(row['Cport_fF'])*1e-15 for row in rows]);Cr=np.array([float(row['Cground_pF'])*1e-12+float(row['Cqr_fF'])*1e-15 for row in rows]);Ls=np.full(12,rr*gg/bw);Cs=1/(w0*w0*Ls);Cf=np.full(12,gg/(rr*bw));Lf=1/(w0*w0*Cf)
# bus algebra Vbus=2 Vin + R sum i_series; no fictitious bus C. current oriented branch to bus.
C=np.block([[np.diag(Cr+Cp),-np.diag(Cp)],[-np.diag(Cp),np.diag(Cf+Cp)]]);Ci=np.linalg.inv(C);A=np.zeros((72,72));A[:24,24:60]=-Ci@np.block([[np.eye(12),np.zeros((12,24))],[np.zeros((12,12)),np.eye(12),np.eye(12)]])/rr;A[36:48,12:24]=np.diag(rr/Lf);A[48:60,12:24]=np.diag(rr/Ls);A[48:60,48:60]=-np.outer(rr/Ls,np.ones(12));A[48:60,60:72]=-np.diag(rr/Ls);A[60:72,48:60]=np.diag(1/(rr*Cs));source=np.zeros(72);source[48:60]=-2*rr/Ls;source*=1e-9;A*=1e-9
# All-word continuous-time energy proxy envelope; positive-frequency modal interpolation and negative-mode triangle bound.
words=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;chi=1.4880952380952384e6;T=600.;tail=159.155;freq=fr;w=2*np.pi*freq*1e-9;amps=np.sqrt(freq/6.5e9);outvec=np.zeros(72);outvec[48:60]=1;means=np.zeros((4096,12),complex);peaks=[];samplepeaks=[];slow=1.;maxres=0.;end=[]
def integ(s,t):return np.where(abs(s)<1e-13,t,np.expm1(s*t)/np.where(abs(s)<1e-13,1,s))
J=integ(1j*(w[None,:]-w[:,None]),T);gram=J/T;e,U=np.linalg.eigh(gram);W=U@np.diag(1/np.sqrt(e))@U.conj().T
h0=.5;t=np.linspace(0,T,round(T/h0)+1);t2=np.linspace(0,tail,int(np.ceil(tail/h0))+1);Edrive=np.exp(1j*w[:,None]*t)
for i,z in enumerate(words):
 Lr=1/((Cr+Cp)*(2*np.pi*(fr+z*chi))**2);A[24:36,:12]=np.diag(rr/Lr)*1e-9;ev,V=eig(A);Vi=np.linalg.inv(V);assert ev.real.max()<0;slow=min(slow,-ev.real.max());maxres=max(maxres,float(np.linalg.norm(A@V-V*ev)))
 Y=V@((Vi@source)[:,None]/(1j*w[None,:]-ev[:,None]));o=(outvec@Y+1)*amps;initial=-(Vi@Y)@amps;ot=(outvec@V)*initial;means[i]=(J@o+integ(ev[None,:]-1j*w[:,None],T)@ot)/np.sqrt(T)
 # convert 2-component local proxy to units sqrt(seconds), then n=flux*||v||^2
 scale=np.r_[np.sqrt((Cr+Cp)*rr/2*6.5e9/fr),np.sqrt(Lr/(2*rr)*6.5e9/fr)];inds=np.r_[np.arange(12),np.arange(24,36)];VD=V[inds]*scale[:,None];Cdrive=Y[inds]*scale[:,None]*amps[None,:];Cmode=VD*initial[None,:];sel=ev.imag>=0;Cplus=np.c_[Cdrive,Cmode[:,sel]];Cminus=Cmode[:,~sel];freqs=np.r_[1j*w,ev[sel]]
 def env(Cplus,Cminus,freqs,grid,expvals=None):
  if expvals is None:expvals=np.exp(freqs[:,None]*grid)
  y=Cplus@expvals;N=np.sqrt(abs(y[:12])**2+abs(y[12:])**2);mx=N.max(axis=1);term=np.sqrt(abs(Cplus[:12])**2+abs(Cplus[12:])**2);hi=np.sqrt(abs(Cminus[:12])**2+abs(Cminus[12:])**2).sum(axis=1);dd=(term*abs(freqs[None,:]-1j*w[:,None])**2).sum(axis=1);return mx+hi+h0*h0/8*dd,mx
 on,sm=env(Cplus,Cminus,freqs,t,np.vstack([Edrive,np.exp(ev[sel,None]*t)]));q=initial*np.exp(ev*T)+(Vi@Y)@(amps*np.exp(1j*w*T));Coff=VD*q[None,:];off,sm2=env(Coff[:,sel],Coff[:,~sel],ev[sel],t2);peaks.append(max(on.max(),off.max())**2);samplepeaks.append(max(sm.max(),sm2.max())**2);end.append(np.max(np.sqrt(abs((Coff@np.exp(ev*tail))[:12])**2+abs((Coff@np.exp(ev*tail))[12:])**2))**2)
 if i%1024==0: print('word',i,flush=True)
flux=8/max(peaks);M=means@W.T*np.sqrt(flux*1e-9);ph=[]
for j in range(12):
 ix=np.flatnonzero(words[:,j]==-1);ph.append(np.angle(np.mean(M[ix+(1<<j),j]-M[ix,j])))
H=(M*np.exp(-1j*np.array(ph))).real;np.save(P/'r08_integer_codebook.npy',np.rint(H*1e6).astype(np.int64));np.savez_compressed(P/'r08_common_600_codebook.npz',means=means,words=words,flux=flux,phases=ph,gram=gram,energy_upper=np.array(peaks),sample_low=np.array(samplepeaks));res=dict(pulse_ns=T,tail_ns=tail,grid_ns=h0,nominal_words=4096,energy_word_count=len(peaks),numerical_continuous_energy_envelope_at_unit_flux=max(peaks),low_part_sample_max=max(samplepeaks),incident_flux=flux,max_end_energy_proxy=flux*max(end),slowest_modal_decay_per_ns=slow,max_eigen_residual=maxres,incident_energy_48_J=4*flux*h*sum(fr)*T*1e-9,scope='Analytic interpolation inequality on nominal modal expansion, numerical coefficients and eigensolves not interval-enclosed. All words, both on/off, local harmonic energy proxy, not dressed photon cap. Fixed integer codebook for exact decoder arithmetic.')
(P/'r08_common_600.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
