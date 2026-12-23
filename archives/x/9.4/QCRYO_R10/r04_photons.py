#!/usr/bin/env python3
"""Check the inherited eight-photon restriction; the local RLC energy proxy is not a dressed photon operator."""
from pathlib import Path
import json,csv,numpy as np
from scipy.linalg import eig
P=Path(__file__).resolve().parent;r=list(csv.DictReader((P/'robust_filter.csv').open()));d=json.load(open(P/'r04_bus.json'));fo=np.array(d['tones_GHz'])*1e9;h=6.62607015e-34;fref=6.5e9;flux=8*2*np.pi*8e6/4
cc=np.array([float(a['Cqr_fF'])*1e-15 for a in r]);cp=np.array([float(a['Cport_fF'])*1e-15 for a in r]);cg=np.array([float(a['Cground_pF'])*1e-12 for a in r]);L=np.array([float(a['Lr_nH'])*1e-9 for a in r]);C=cg+cc+cp;R=.005;Ln=8e-9;Cn=1/((2*np.pi*5e9)**2*Ln);f0=1/(2*np.pi*np.sqrt(L*C));z=((np.arange(4096)[:,None]>>np.arange(12))&1)*2-1;fz=f0[None,:]+z*1.4880952380952384e6;Lz=1/(C[None,:]*(2*np.pi*fz)**2)
V=[];I=[]
for f in fo:
 w=2*np.pi*f;B=w*C-1/(w*Lz);Y=1/(R+1j*(w*Ln-1/(w*Cn)))+1j*np.sum(w*cp-(w*cp)**2/B,axis=1);S=(1-50*Y)/(1+50*Y);v=(1+S)[:,None]*(w*cp/B)*np.sqrt(50*h*f*flux);V.append(v);I.append(v/(1j*w*Lz))
V=np.array(V);I=np.array(I);proxy=(C[None,:]*np.sum(abs(V),axis=0)**2+Lz*np.sum(abs(I),axis=0)**2)/(2*h*fz);idx=np.unravel_index(np.argmax(proxy),proxy.shape)
# Evaluate selected candidate states in the exact switched-on conditional RLC model.
CM=np.block([[np.diag(C),-cp[:,None]],[-cp[None,:],np.array([[cp.sum()]])]]);Ci=np.linalg.inv(CM);ee=np.eye(13)[:,-1];G=np.outer(ee,ee)/50;Rm=np.diag([0.]*12+[R]);source=np.r_[2*Ci@ee/50,np.zeros(14)]*1e-9;w=2*np.pi*fo*1e-9;times=np.arange(0,420.001,.05);best=(0,None,None,None)
for k in sorted(set([0,4095,int(idx[0]),*np.argsort(proxy.max(axis=1))[-12:].tolist()])):
 Li=np.diag(1/np.r_[Lz[k],Ln]);A=np.block([[-Ci@G,-Ci/50,np.zeros((13,1))],[50*Li,-Li@Rm,(-50*Li@ee)[:,None]],[np.zeros((1,13)),ee[None,:]/(50*Cn),np.zeros((1,1))]])*1e-9;ev,U=eig(A);Ui=np.linalg.inv(U);X=U@((Ui@source)[:,None]/(1j*w[None,:]-ev[:,None]));amp=np.sqrt(50*h*fo*flux);x=X@(amp[:,None]*np.exp(1j*w[:,None]*times)) + U@((-(Ui@X)@amp)[:,None]*np.exp(ev[:,None]*times));p=(C[:,None]*abs(x[:12])**2+Lz[k,:,None]*abs(x[13:25]/50)**2)/(2*h*fz[k,:,None]);j,t=np.unravel_index(np.argmax(p),p.shape)
 if p[j,t]>best[0]:best=(float(p[j,t]),int(k),int(j),float(times[t]))
out=dict(steady_triangle_upper_proxy=float(proxy.max()),steady_upper_word=int(idx[0]),steady_upper_resonator=int(idx[1])+1,sampled_transient_max_proxy=best[0],sampled_word=best[1],sampled_resonator=best[2]+1,sampled_time_ns=best[3],scope='Nominal effective RLC energy proxy; triangle bound applies to steady-state phasors only. Time samples are not a global upper bound or a quantum dressed-photon bound.')
(P/'r04_photons.json').write_text(json.dumps(out,indent=2));print(out)
