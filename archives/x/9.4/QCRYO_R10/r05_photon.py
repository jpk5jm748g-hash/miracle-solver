#!/usr/bin/env python3
"""All-word interval interpolation; floating-point evaluation, not directed rounding."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[key]='1'
import numpy as np, json,csv,time,sys
from scipy.linalg import eig, cholesky
from pathlib import Path
P=Path(__file__).resolve().parent
r=list(csv.DictReader(open(P/'robust_filter.csv'))); data=json.load(open(P/'r04_bus.json'));fo=np.array(data['tones_GHz'])*1e9;h=6.62607015e-34;fref=6.5e9;flux=8*2*np.pi*8e6/4
cc=np.array([float(a['Cqr_fF'])*1e-15 for a in r]);cp=np.array([float(a['Cport_fF'])*1e-15 for a in r]);cg=np.array([float(a['Cground_pF'])*1e-12 for a in r]);L=np.array([float(a['Lr_nH'])*1e-9 for a in r]);C=cg+cc+cp;R=.005;Ln=8e-9;Cn=1/((2*np.pi*5e9)**2*Ln);f0=1/(2*np.pi*np.sqrt(L*C));z=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;fz=f0[None,:]+z*1.4880952380952384e6;Lz=1/(C[None,:]*(2*np.pi*fz)**2)
CM=np.block([[np.diag(C),-cp[:,None]],[-cp[None,:],np.array([[cp.sum()]])]]);Ci=np.linalg.inv(CM);ee=np.eye(13)[:,-1];G=np.outer(ee,ee)/50;Rm=np.diag([0.]*12+[R]);source=np.r_[2*Ci@ee/50,np.zeros(14)]*1e-9;w=2*np.pi*fo*1e-9;T=420.;tail=159.154943;vscale=np.sqrt(50*h*fref*flux);amp=np.sqrt(fo/fref)
Wc=cholesky(CM,lower=False)*vscale/np.sqrt(2*h*fref);ton=np.linspace(0,T,4201);toff=np.linspace(0,tail,1593);F=np.exp(1j*w[:,None]*ton);out=[];maxres=0.;maxerr=0.;maxpass=-np.inf;maxsample=0.;maxupper=0.;maxoff=0.;start=time.time()
refine="--refine" in sys.argv
if refine:
 coarse=np.loadtxt(P/"r05_photon_coarse.csv",delimiter=",",skiprows=1); indices=coarse[(coarse[:,2]>7.95)|(coarse[:,4]>7.95),0].astype(int);ton=np.linspace(0,T,21001);toff=np.linspace(0,tail,7961);F=np.exp(1j*w[:,None]*ton)
else: indices=range(4096)
for k in indices:
 Li=np.diag(1/np.r_[Lz[k],Ln]);A=np.block([[-Ci@G,-Ci/50,np.zeros((13,1))],[50*Li,-Li@Rm,(-50*Li@ee)[:,None]],[np.zeros((1,13)),ee[None,:]/(50*Cn),np.zeros((1,1))]])*1e-9
 W=np.zeros((27,27));W[:13,:13]=Wc;W[13:26,13:26]=np.diag(np.sqrt(np.r_[Lz[k],Ln])*vscale/(50*np.sqrt(2*h*fref)));W[26,26]=np.sqrt(Cn)*vscale/np.sqrt(2*h*fref)
 Wi=np.linalg.inv(W);B=W@A@Wi;b=W@source;maxpass=max(maxpass,np.linalg.eigvalsh((B+B.T)/2)[-1]);e,U=eig(B);assert e.real.max()<0;Ui=np.linalg.inv(U);X=np.linalg.solve(1j*w[:,None,None]*np.eye(27)-B,b[None,:,None])[:,:,0].T*amp
 c=-Ui@X.sum(axis=1);Y=U*c;onres=np.linalg.norm(B@X-X*(1j*w)+b[:,None]*amp,axis=0).sum();er=np.linalg.norm(B@Y-Y*e,axis=0);err=T*onres+np.sum(er*(-np.expm1(e.real*T)/(-e.real)))+np.linalg.norm(X.sum(axis=1)+Y.sum(axis=1));maxres=max(maxres,float(onres),float(er.sum()))
 Pj=np.zeros((24,27));Pj[np.arange(12),np.arange(12)]=np.sqrt(C)*vscale/np.sqrt(2*h*fz[k]);Pj[12+np.arange(12),13+np.arange(12)]=np.sqrt(Lz[k])*vscale/(50*np.sqrt(2*h*fz[k]));Pj=Pj@Wi
 local_norm=np.sqrt(np.sum(abs(Pj[:12])**2,axis=1)+np.sum(abs(Pj[12:])**2,axis=1));Xl=Pj@X;Yl=Pj@Y
 wp=np.r_[2*np.pi*fz[k]*1e-9,2*np.pi*fz[k]*1e-9];a2=(abs(Xl)*np.minimum(abs(1j*(w[None,:]-wp[:,None]))**2*(ton[1]-ton[0])**2/8,2)).sum(axis=1)+(abs(Yl)*np.minimum(abs(e[None,:]-1j*wp[:,None])**2*(ton[1]-ton[0])**2/8,2)).sum(axis=1)
 interp=np.hypot(a2[:12],a2[12:])
 v=Xl@F+Yl@np.exp(e[:,None]*ton);sm=np.sqrt(np.max(abs(v[:12])**2+abs(v[12:])**2,axis=1));up=sm+interp+local_norm*err
 yT=X@F[:,-1]+Y@np.exp(e*T);co=Ui@yT;Z=U*co;err2=err+np.linalg.norm(Z.sum(axis=1)-yT)+np.sum(np.linalg.norm(B@Z-Z*e,axis=0)*(-np.expm1(e.real*tail)/(-e.real)));Zl=Pj@Z
 a2=(abs(Zl)*np.minimum(abs(e[None,:]-1j*wp[:,None])**2*(toff[1]-toff[0])**2/8,2)).sum(axis=1);interp2=np.hypot(a2[:12],a2[12:])
 v=Zl@np.exp(e[:,None]*toff);sm2=np.sqrt(np.max(abs(v[:12])**2+abs(v[12:])**2,axis=1));up2=sm2+interp2+local_norm*err2
 maxerr=max(maxerr,float(err),float(err2));maxsample=max(maxsample,float(max(sm.max(),sm2.max())**2));maxupper=max(maxupper,float(up.max()**2));maxoff=max(maxoff,float(up2.max()**2));out.append([k,float(sm.max()**2),float(up.max()**2),float(sm2.max()**2),float(up2.max()**2),float(err2)])
 if k%512==0:print(k,maxsample,maxupper,maxoff,time.time()-start,flush=True)
if refine:
 for a in out:coarse[int(a[0])]=a
 out=coarse; maxsample=max(out[:,1].max(),out[:,3].max());maxupper=out[:,2].max();maxoff=out[:,4].max();maxerr=out[:,5].max()
else:np.savetxt(P/"r05_photon_coarse.csv",out,delimiter=",",header="word,on_sample,on_interpolation_upper_float,tail_sample,tail_interpolation_upper_float,state_residual_bound_float",comments="")
np.savetxt(P/'r05_photon_words.csv',out,delimiter=',',header='word,on_sample,on_interpolation_upper_float,tail_sample,tail_interpolation_upper_float,state_residual_bound_float',comments='')
res=dict(words=4096,on_ns=T,tail_ns=tail,coarse_dt_on_ns=.1,refined_dt_on_ns=float(ton[1]-ton[0]),refined_words=len(indices) if refine else 0,max_sample_proxy=maxsample,max_on_upper_float=maxupper,max_tail_upper_float=maxoff,max_state_error_float=maxerr,max_residual_float=maxres,max_passivity_residual=maxpass,scope='Nominal RLC proxy; float evaluation of interpolation/Duhamel bounds, not directed-rounded; not dressed photons.')
(P/'r05_photon.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
