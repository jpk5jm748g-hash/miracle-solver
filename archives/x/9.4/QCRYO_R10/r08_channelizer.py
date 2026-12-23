#!/usr/bin/env python3
"""Independent terminated filter cells; rational finite spectral-table bounds and nominal transient calculation.
No actual common-port channelizer, dressed driven instrument, or interval eigensolve is claimed."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,csv,json,math
from fractions import Fraction as F
from pathlib import Path
from scipy.linalg import eig
from scipy.special import ndtr
P=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(P/'robust_filter.csv'))); spec=list(csv.DictReader(open(P/'r07_spectral.csv')))
pi_hi=F('3.14159265358979323846264338327950289'); pi_lo=pi_hi-F('1e-35'); g=F(7,5); R=F(50); h=6.62607015e-34
# rational interval operations (all values in GHz, F in SI for a)
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sq(a):return (0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
def ratio_interval(f0,Cp,B,f,delta=F('.001')):
 # exact design f0; spectral frequency uncertainty explicitly stipulated +/-1 MHz
 # ratio ReY(f)/ReY(f0), 50-ohm bath; capacitive coupling is retained.
 fl,fh=f-delta,f+delta; x=((fl-f0*f0/fl)/B,(fh-f0*f0/fh)/B)
 ax=(1/(2*pi_hi*fh*10**9*Cp*R),1/(2*pi_lo*fl*10**9*Cp*R))
 gx=mul((g,g),x); d=add((F(1),F(1)),neg(sq(gx)))
 d1=add((F(1),F(1)),mul(ax,gx));d2=add(gx,neg(mul(ax,d)))
 den=add(sq(d1),sq(d2))[0];assert den>0
 a0=1/(2*pi_lo*f0*10**9*Cp*R)
 return (1+a0*a0)/den

def spectral(B):
 rates={};maxrat=0
 for a in spec:
  i=int(a['tone']);row=rows[i-1];f0=F(row['fr_GHz']);Cp=F(row['Cport_fF'])*F('1e-15');f=F(a['f_GHz']);weight=F(a['weight'])+F('1e-10')
  r=ratio_interval(f0,Cp,B,f);maxrat=max(maxrat,r);key=(i,int(a['N']),int(a['source']));rates[key]=rates.get(key,F(0))+2*pi_hi*8*10**6*weight*r
 return max(rates.values()),maxrat,len(rates)

def transient(row,B,T=420.,tail=159.154943,dt=.1):
 fr=float(row['fr_GHz'])*1e9;w0=2*np.pi*fr;bw=2*np.pi*float(B)*1e9;R=50.;gg=float(g);Cp=float(row['Cport_fF'])*1e-15;Cr=float(row['Cground_pF'])*1e-12+float(row['Cqr_fF'])*1e-15
 Ls=R*gg/bw;Cs=1/(w0*w0*Ls);Cf=gg/(R*bw);Lf=1/(w0*w0*Cf);C=np.array([[Cr+Cp,-Cp],[-Cp,Cf+Cp]]);Ci=np.linalg.inv(C);results=[]
 # Nominal dispersive half-splitting 1.488 MHz, resonance including port capacitance.
 wdrive=w0; t=np.arange(0,T+dt/2,dt);tt=np.arange(0,tail+dt/2,dt);tail=tt[-1];w=wdrive*1e-9
 def eval_cell(sign):
  Lr=1/((Cr+Cp)*(2*np.pi*(fr+sign*1.4880952380952384e6))**2)
  A=np.zeros((6,6));A[:2,2:5]=-Ci@np.array([[1.,0,0],[0,1,1]])/R
  A[2,0]=R/Lr;A[3,1]=R/Lf;A[4,1]=R/Ls;A[4,4]=-R/Ls;A[4,5]=-R/Ls;A[5,4]=1/(R*Cs);A*=1e-9
  source=np.zeros(6);source[4]=-2*R/Ls*1e-9
  ev,V=eig(A);Vi=np.linalg.inv(V);assert np.max(ev.real)<0
  y=V@((Vi@source)/(1j*w-ev));modal=Vi@y
  on=y[:,None]*np.exp(1j*w*t)[None,:]-V@(modal[:,None]*np.exp(ev[:,None]*t))
  off=V@((Vi@on[:,-1])[:,None]*np.exp(ev[:,None]*tt));out=(on[4]+np.exp(1j*w*t));outoff=off[4]
  # RMS voltage convention, 1 V incident -> 1/R W. local energy proxy uses Cr+Cp and Lr, not exact dressed photon number.
  U=.5*((Cr+Cp)*np.abs(on[0])**2+Lr*np.abs(on[2]/R)**2);Uoff=.5*((Cr+Cp)*np.abs(off[0])**2+Lr*np.abs(off[2]/R)**2)
  n_per_flux=max(np.max(U),np.max(Uoff))*R/(h*fr)*h*fr # seconds: U / incident power
  return out,outoff,n_per_flux,float(np.max(ev.real)),float(Uoff[-1]/max(np.max(U),np.max(Uoff))),float(np.linalg.norm(A@V-V*ev))
 a,b=eval_cell(-1),eval_cell(1);flux=8/max(a[2],b[2]);dist=flux*np.trapezoid(abs(a[0]-b[0])**2,t)*1e-9;disttail=flux*np.trapezoid(abs(a[1]-b[1])**2,tt)*1e-9
 return dict(tone=int(row['tone']),fr_GHz=fr/1e9,B_MHz=float(B)*1000,series_L_nH=Ls*1e9,series_C_fF=Cs*1e15,shunt_L_pH=Lf*1e12,shunt_C_pF=Cf*1e12,incident_photon_flux=flux,on_distance2=dist,tail_distance2=disttail,assignment_eta_half=float(ndtr(-np.sqrt(.5*dist))),assignment_eta_half_with_tail=float(ndtr(-np.sqrt(.5*(dist+disttail)))),max_end_energy_fraction=max(a[4],b[4]),slowest_decay_per_ns=-max(a[3],b[3]),incident_energy_J=flux*h*fr*T*1e-9,eig_residual=max(a[5],b[5]))
if __name__=='__main__':
 allrows=[];summary=[]
 for bw in [40,60,80,100,120]:
  B=F(bw,1000); rate,ratio,n=spectral(B);v=[transient(row,B) for row in rows];allrows+=v
  z=dict(B_MHz=bw,max_harmonic_spectral_hazard_s_inv=float(rate),max_admittance_ratio=float(ratio),sources=n,word_assignment_union_eta_half=4*sum(x['assignment_eta_half'] for x in v),word_assignment_union_eta_half_with_tail=4*sum(x['assignment_eta_half_with_tail'] for x in v),max_end_energy_fraction=max(x['max_end_energy_fraction'] for x in v),incident_energy_48_J=4*sum(x['incident_energy_J'] for x in v));summary.append(z);print(z,flush=True)
 with open(P/'r08_channelizer.csv','w') as f:w=csv.DictWriter(f,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
 (P/'r08_channelizer.json').write_text(json.dumps(dict(rows=summary,scope='Rational bounds on supplied finite R07 table with assumed +/-1MHz and +1e-10 weight margin, ideal exact filter components, independent 50ohm baths and flat calibrated rate factor; nominal harmonic transient, independent binary coherent receivers, sampled local energy proxy capped at 8; no all-state physical QND or combining network certification.'),indent=2))
