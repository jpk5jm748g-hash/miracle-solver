#!/usr/bin/env python3
"""Driven local multilevel RWA + photon loss, total-number cutoff. Strang splitting; numerical diagnostic, no full bus/instrument claim."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np, json,csv,sys,math
from scipy.linalg import eigh,eigh_tridiagonal
from pathlib import Path
P=Path(__file__).resolve().parent; rows=list(csv.DictReader(open(P/'robust_filter.csv'))); tones=json.load(open(P/'r04_bus.json'))['tones_GHz']; EC=.22311025; EJ=15.34756270
n=np.arange(-32,33); E,U=eigh_tridiagonal(4*EC*n*n,np.full(len(n)-1,-EJ/2));E-=E[0];mat=np.abs(U.T@(n[:,None]*U)); ratios=np.array([mat[j,j+1]/mat[0,1] for j in range(8)])

def run(tone,L,J,dt):
 row=rows[tone-1]; fr=float(row['fr_GHz']); g=float(row['g_MHz'])/1000; f=tones[tone-1]; kap=2*np.pi*.008; eps=kap*np.sqrt(8)/2; states=[(j,N-j) for N in range(L+1) for j in range(min(J,N+1))]; idx={a:i for i,a in enumerate(states)}; d=len(states); a=np.zeros((d,d));H=np.zeros((d,d));Ntot=np.array([sum(x) for x in states]);ph=np.array([x[1] for x in states]); basis=[]
 for i,(j,p) in enumerate(states):
  H[i,i]=E[j]+fr*p-f*(j+p)
  if p: a[idx[j,p-1],i]=np.sqrt(p)
  if p and j+1<J:
   l=idx[j+1,p-1];H[l,i]=H[i,l]=g*ratios[j]*np.sqrt(p)
 for N in range(L+1):
  ii=np.where(Ntot==N)[0];w,W=eigh(H[np.ix_(ii,ii)]);W=W[:,::-1]
  for j in range(min(J,N+1)):
   v=np.zeros(d);v[ii]=W[:,j];basis.append((j,N,v))
 S=[sum(np.outer(v,v) for jj,nn,v in basis if jj==j) for j in (0,1)]; initial=[next(v for jj,N,v in basis if jj==j and N==j) for j in (0,1)]; rhos=np.array([np.outer(v,v).astype(complex) for v in initial]);
 def pop(r): return np.real(np.einsum('aii->ai',r))
 def evolve(duration,drive,dt,rhos,max_ph,boundary,err,leak):
  steps=round(duration/dt);dt=duration/steps;eta=np.exp(-kap*dt);F=2*np.pi*H+1j*drive*(a.T-a);w,W=eigh(F);K=(W*np.exp(-1j*w*dt/2))@W.conj().T;Kc=K.conj().T
  kraus=[]
  for l in range(L+1):
   dst=np.array([i for i,(j,p) in enumerate(states) if (j,p+l) in idx]);src=np.array([idx[states[i][0],states[i][1]+l] for i in dst]); amp=np.array([math.sqrt(math.comb(int(ph[i]),l)*(1-eta)**l*eta**int(ph[i]-l)) for i in src]);
   if len(amp):kraus.append((dst,src,np.outer(amp,amp)))
  integ=np.zeros(2); prev=np.sqrt(np.maximum(pop(rhos)[:,Ntot==L].sum(axis=1),0));
  for k in range(steps):
   rhos=K@rhos@Kc; B=np.zeros_like(rhos)
   for dst,src,w in kraus:B[:,dst[:,None],dst]+=rhos[:,src[:,None],src]*w
   rhos=K@B@Kc;po=pop(rhos);max_ph=np.maximum(max_ph,po@ph);b=np.maximum(po[:,Ntot==L].sum(axis=1),0);boundary=np.maximum(boundary,b);integ+=dt*(prev+np.sqrt(b))/2;prev=np.sqrt(b);err=max(err,float(np.max(abs(po.sum(axis=1)-1))))
   leak=np.maximum(leak,1-np.real(np.einsum('aij,aji->a',rhos,np.array(S))))
  return rhos,max_ph,boundary,err,leak,integ*abs(drive)*np.sqrt(L+1)
 max_ph=np.zeros(2);boundary=np.zeros(2);leak=np.zeros(2)
 rhos,max_ph,boundary,err,leak,integ=evolve(420.,eps,dt,rhos,max_ph,boundary,0.,leak);on=(1-np.real(np.einsum('aij,aji->a',rhos,np.array(S)))).tolist();rhos,max_ph,boundary,err,leak,_=evolve(159.154943,0.,dt,rhos,max_ph,boundary,err,leak);last=(1-np.real(np.einsum('aij,aji->a',rhos,np.array(S)))).tolist()
 return dict(tone=tone,dimension=d,cutoff=L,levels=J,dt_ns=dt,fr_GHz=fr,drive_GHz_rad_per_ns=eps,drive_tone_GHz=f,max_sample_photons=max_ph.tolist(),max_sample_boundary=boundary.tolist(),cutoff_integral_trapezoid=integ.tolist(),max_branch_error=leak.tolist(),pulse_end_branch_error=on,tail_end_branch_error=last,trace_residual=err,scope='Local single-mode RWA, zero-temperature bare photon loss, nominal tone and local incident drive; excludes connected bus, filtering of quantum emission, non-RWA, offsets, measurement detector. Split-step and integral estimates not interval certified.')
if __name__=='__main__':
 t,L,J=map(int,sys.argv[1:4]);dt=float(sys.argv[4]); r=run(t,L,J,dt);(P/f'r07_readout_t{t}_L{L}_J{J}_dt{dt:g}.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2),flush=True)
