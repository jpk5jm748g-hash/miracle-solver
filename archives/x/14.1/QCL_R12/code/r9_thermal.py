"""3D finite-volume, temperature-dependent mid-IR surrogate. Not a physical full-stack solve.
Neumann sides; identical Robin sinks; cell-centred grid; positive inverse and residual bound.
"""
import json,itertools,numpy as np
from scipy.fft import dctn,idctn
from scipy.linalg import eigh_tridiagonal
from r3 import D
W,L,t=12e-6,3e-3,3.588e-6

def solve(ns,shape,kz,kp,rb,grid,Ts=275.,m=24):
 nx,ny,nz=grid;dx,dy,dz=W/nx,L/ny,t/nz
 rows=[r for r in json.loads((D/'r6_midthermal.json').read_text()) if r['ns_m2']==ns and 275<=r['T_K']<=400]
 T=np.array([v['T_K'] for v in rows]);p=np.array([v['Pin_area_Wm2'] for v in rows]);o=np.array([v['Pout_area_Wm2'] for v in rows]);g=np.array([v['darkgain_cm']-v['loss_cm'] for v in rows]);j=np.array([v['J_kAcm2'] for v in rows]);h=p-o
 assert np.all(np.diff(h)<0)
 xx=(np.arange(nx)+.5)/nx;yy=(np.arange(ny)+.5)/ny
 a=(1+shape*np.cos(2*np.pi*xx[:,None])*np.cos(2*np.pi*m*yy[None,:]))[:,:,None]
 # m must be resolved. use m=2 for the convergence family.
 assert ny>2*m and nx>2 and abs(a.mean()-1)<1e-13 and a.min()>0
 lamx=4*kp*np.sin(np.pi*np.arange(nx)/(2*nx))**2/dx**2;lamy=4*kp*np.sin(np.pi*np.arange(ny)/(2*ny))**2/dy**2
 diag=np.full(nz,2*kz/dz**2);off=np.full(nz-1,-kz/dz**2);bc=1/(dz*(rb+dz/(2*kz)));diag[[0,-1]]=kz/dz**2+bc
 z,V=eigh_tridiagonal(diag,off);eig=lamx[:,None,None]+lamy[None,:,None]+z[None,None,:]
 def inv(q):return idctn((dctn(q,axes=(0,1),norm='ortho')@V/eig)@V.T,axes=(0,1),norm='ortho')
 def op(u):return idctn(((dctn(u,axes=(0,1),norm='ortho')@V)*eig)@V.T,axes=(0,1),norm='ortho')
 interp=lambda field,v:np.interp(field,T,v)
 q=lambda u:a*interp(Ts+u,h)/t
 B=inv(np.ones((nx,ny,nz)));norm=float(B.max());Lh=max(abs(np.diff(h)/np.diff(T)));contract=norm*(1+shape)*Lh/t
 U=(1+shape)*h[0]*B/t;u=U.copy()
 assert contract<1
 for it in range(500):
  v=inv(q(u));delta=float(np.max(abs(v-u)));u=v
  if delta<2e-9:break
 residual=float(np.max(abs(op(u)-q(u))));err=residual*norm
 temp=Ts+u;bound=Ts+(1+shape)*h[0]*(t/(8*kz)+rb/2);low=Ts+(1-shape)*h[-1]*rb/2
 assert temp.min()>=Ts-1e-9
 Pin=float((a*interp(temp,p)).mean());Pout=float((a*interp(temp,o)).mean());H=Pin-Pout;face=float((u[:,:,0].mean()+u[:,:,-1].mean())/(rb+dz/(2*kz)))
 return dict(ns=ns,shape=shape,kz=kz,kp=kp,rb=rb,grid=list(grid),Ts=Ts,m=m,contract=contract,iterations=it+1,delta=delta,residual_Wm3=residual,discrete_error_K=err,continuous_lower_K=low,continuous_upper_K=bound,peak_K=float(temp.max()),min_K=float(temp.min()),mean_K=float(temp.mean()),gain_margin_min_cm=float(interp(temp,g).min()),local_J_max_kAcm2=float((a*interp(temp,j)).max()),nominal_J_max_kAcm2=float(interp(temp,j).max()),average_J_kAcm2=float((a*interp(temp,j)).mean()),Pin_W=float(Pin*W*L),Pout_W=float(Pout*W*L),eta_chip=Pout/Pin,eta_system=Pout/(Pin+H*(300/Ts-1)),balance_W=float(abs(face-H)*W*L),temperature_qualified=bool(bound<=400 and low>=275),local_current_qualified=bool((1+shape)*j.max()<=5),nominal_current_qualified=bool(j.max()<=5))

if __name__=='__main__':
 rows=[]
 for ns,f,k,rb in itertools.product([8e14,9e14],[0.,.025,.1,.5],[20.,45.],[1e-8,5e-8]):
  for grid in [(12,24,8),(24,48,16)]:
   r=solve(ns,f,k,40.,rb,grid,m=2);rows.append(r)
   print(ns,f,k,rb,grid,r['peak_K'],r['eta_system'],r['continuous_upper_K'],r['local_current_qualified'],flush=True)
 (D/'r9_thermal.json').write_text(json.dumps(rows,indent=2))
