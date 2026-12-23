#!/usr/bin/env python3
"""Exact rational common-port loss bound and numerical finite-time 4096-word receiver."""
import csv,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import eig
from scipy.spatial.distance import cdist
from scipy.special import ndtr
P=Path(__file__).resolve().parent
rows=list(csv.DictReader((P/'robust_filter.csv').open()));q=lambda x:F(str(x))
pl=F('3.14159265358979323846264338327950288');ph=pl+F(1,10**35)
def atn(x,n):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atn(F(1,5),40);c,d=atn(F(1,239),20);assert pl<16*a-4*d<16*b-4*c<ph
lo=F('.995');hi=F('1.005');Cq=F('86.819e-15');Ln=F('8e-9')
def ceiling(df,trim,R):
 R=q(R);wl=2*pl*(5000000000-df);wh=2*ph*(5000000000+df);w0l=2*pl*(5000000000-trim);w0h=2*ph*(5000000000+trim)
 X=Ln*hi*max(w0h**2/wl-wl,wh-w0l**2/wh);Z=R+X;B=F(0);v2=F(0)
 for a in rows:
  cc=q(a['Cqr_fF'])*F('1e-15');cp=q(a['Cport_fF'])*F('1e-15');cg=q(a['Cground_pF'])*F('1e-12');L=q(a['Lr_nH'])*F('1e-9')
  gap=1/(wh*L*hi)-wh*(cg+cc+cp)*hi;assert gap>0
  B+=wh*cp*hi+(wh*cp*hi)**2/gap;v2+=(wh**2*cp*cc*hi**2/gap)**2/(Cq*lo)
 assert B*Z<1
 r=(R+(R*R+X*X)/50)*v2/(1-B*Z)**2
 return dict(halfband_Hz=df,trim_Hz=trim,Rmax_ohm=float(R),upper_s_inv=float(r),ceiling_s_inv=-(-r.numerator//r.denominator),exact_fraction=str(r))
bounds=[ceiling(5000000,1000000,'.03'),ceiling(500000,100000,'.005'),ceiling(1000000,100000,'.005'),ceiling(14000000,100000,'.005'),ceiling(7500000,100000,'.005')]
fr=np.array([float(x['fr_GHz'])*1e9 for x in rows]);Cc=np.array([float(x['Cqr_fF'])*1e-15 for x in rows]);Cp=np.array([float(x['Cport_fF'])*1e-15 for x in rows]);Cg=np.array([float(x['Cground_pF'])*1e-12 for x in rows]);L=np.array([float(x['Lr_nH'])*1e-9 for x in rows]);C=Cg+Cc+Cp;R=.005;Ln=8e-9;Cn=1/((2*np.pi*5e9)**2*Ln);chi=1.4880952380952384e6
f0=1/(2*np.pi*np.sqrt(L*C));z=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;Lz=1/(C[None,:]*(2*np.pi*(f0[None,:]+z*chi))**2)
def steady(f):
 W=2*np.pi*f;B=W*C-1/(W*Lz);Y=1/(R+1j*(W*Ln-1/(W*Cn)))+1j*np.sum(W*Cp-(W*Cp)**2/B,axis=1);return (1-50*Y)/(1+50*Y)
fo=[]
for j in range(12):
 i=np.flatnonzero(z[:,j]==-1);fs=np.linspace(f0[j]-2e6,f0[j]+2e6,41);score=[]
 for f in fs:
  s=steady(f);score.append(np.min(abs(s[i]-s[i+(1<<j)])))
 fo.append(float(fs[np.argmax(score)]))
fo=np.array(fo);w=2*np.pi*fo*1e-9;fref=6.5e9;amp=np.sqrt(fo/fref);flux=8*2*np.pi*8e6/4
Cmat=np.block([[np.diag(C),-Cp[:,None]],[-Cp[None,:],np.array([[Cp.sum()]])]])
Ci=np.linalg.inv(Cmat);ee=np.eye(13)[:,-1];G=np.outer(ee,ee)/50;Rm=np.diag([0.]*12+[R]);source=np.r_[2*Ci@ee/50,np.zeros(14)]*1e-9
Ts=np.array([340.,380.,400.,420.,440.]);means=np.zeros((len(Ts),4096,12),complex);mind=np.inf;maxcond=0.;maxres=0.;check=0.
def integ(s,t):
 return np.where(abs(s)<1e-14,t,np.expm1(s*t)/np.where(abs(s)<1e-14,1,s))
for i in range(4096):
 Li=np.diag(1/np.r_[Lz[i],Ln]);A=np.block([[-Ci@G,-Ci/50,np.zeros((13,1))],[50*Li,-Li@Rm,(-50*Li@ee)[:,None]],[np.zeros((1,13)),ee[None,:]/(50*Cn),np.zeros((1,1))]])*1e-9
 E,U=eig(A);Ui=np.linalg.inv(U);maxcond=max(maxcond,np.linalg.cond(U));maxres=max(maxres,np.linalg.norm(A@U-U*E,2));mind=min(mind,float(-E.real.max()));assert E.real.max()<0
 X=U@((Ui@source)[:,None]/(1j*w[None,:]-E[:,None]));out=(X[12]-1)*amp;trans=U[12]*(-(Ui@X)@amp)
 if i==0:check=float(np.max(abs(out/amp-np.array([steady(f)[i] for f in fo]))))
 for k,t in enumerate(Ts):
  J=integ(1j*(w[None,:]-w[:,None]),t);K=integ(E[None,:]-1j*w[:,None],t);means[k,i]=(J@out+K@trans)/np.sqrt(t)
print('modal',mind,maxcond,maxres,check,flush=True)
results=[]
for k,t in enumerate(Ts):
 Gm=integ(1j*(w[None,:]-w[:,None]),t)/t;ev,U=np.linalg.eigh(Gm);W=U@np.diag(1/np.sqrt(ev))@U.conj().T;M=(means[k]@W.T)*np.sqrt(flux*1e-9*fref/fo.max())
 phases=[]
 for j in range(12):
  ii=np.flatnonzero(z[:,j]==-1);phases.append(np.angle(np.mean(M[ii+(1<<j),j]-M[ii,j])))
 H=(M*np.exp(-1j*np.array(phases))).real
 for mode,code,factor in [('homodyne',H,1.),('heterodyne',np.c_[M.real,M.imag],.5)]:
  dm=np.inf;worst=0.;wc=0.;wm=0.;rob=0.
  for start in range(0,4096,128):
   D=cdist(code[start:start+128],code,'sqeuclidean');D[np.arange(len(D)),np.arange(start,start+len(D))]=np.inf;dm=min(dm,float(D.min()));worst=max(worst,float(ndtr(-np.sqrt(.45*factor*D)).sum(axis=1).max()));wc=max(wc,float((.5*np.exp(-.45*factor*D/2)).sum(axis=1).max())); Xq=np.sqrt(.45*factor*D); wm=max(wm,float((np.exp(-Xq**2/2)/(np.sqrt(2*np.pi)*Xq)).sum(axis=1).max())); Xr=np.sqrt(.45*factor)*np.maximum(np.sqrt(D)-.02,0); rob=max(rob,float(ndtr(-Xr).sum(axis=1).max()))
  results.append(dict(T_ns=float(t),mode=mode,gram_min=float(ev.min()),min_distance2=dm,worst_group_gaussian_union=worst,worst_group_chernoff_union=wc,worst_group_mills_union=wm,word_error_mills_with_tail=4*wm+48*334*(t+159.154943)*1e-9,word_error_with_pair_distance_loss_0p02_and_tail=4*rob+48*334*(t+159.154943)*1e-9,word_error_assignment_upper_numeric=4*worst+48*334*t*1e-9,word_error_with_159ns_tail_upper_numeric=4*worst+48*334*(t+159.154943)*1e-9))
np.savez_compressed(P/'r04_codebook.npz',means=means,tones_Hz=fo,times_ns=Ts,words=z,photonflux=flux)
text=['* R04 common 12-cell harmonic bus; shared 50-ohm load and notch','Vsrc src 0 AC 1','Rsrc src bus 50',f'Ln bus nt {Ln:.12g}',f'Cn nt nr {Cn:.12g}',f'Rn nr 0 {R:.12g}']
for j,a in enumerate(rows,1):
 cc=float(a['Cqr_fF'])*1e-15;cp=float(a['Cport_fF'])*1e-15;cg=float(a['Cground_pF'])*1e-12;l=float(a['Lr_nH'])*1e-9;lq=float(a['Lq_harmonic_nH'])*1e-9
 text += [f'Cq{j} q{j} 0 {float(Cq)-cc:.12g}',f'Lq{j} q{j} 0 {lq:.12g}',f'Cqr{j} q{j} r{j} {cc:.12g}',f'Cr{j} r{j} 0 {cg:.12g}',f'Lr{j} r{j} 0 {l:.12g}',f'Cp{j} r{j} bus {cp:.12g}']
text+=['.ac lin 10001 4G 8G','.end'];(P/'common_bus_r04.cir').write_text('\n'.join(text)+'\n')
out=dict(bounds=bounds,tones_GHz=(fo/1e9).tolist(),min_modal_amplitude_decay_per_ns=mind,max_eigenvector_condition=maxcond,max_eigen_residual=maxres,steady_check_error=check,readout=results,scope='Nominal effective conditional RLC model, float eigensolve and ideal receiver; no uniform photon/leakage or nonlinear transition certificate.')
(P/'r04_bus.json').write_text(json.dumps(out,indent=2));print([(b['halfband_Hz'],b['ceiling_s_inv']) for b in bounds]);print(results)
