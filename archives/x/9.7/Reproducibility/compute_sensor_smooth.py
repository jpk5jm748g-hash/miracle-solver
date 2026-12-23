#!/usr/bin/env python3
"""R49 smooth finite-width readout pickup in R45 same annular geometry.
Complements (does not overwrite) R48 sharp-electrode weighting-mode solve.
Piecewise C1 taper in azimuth and z; all other wall faces grounded.
"""
import numpy as np,json
from pathlib import Path
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline
from scipy.special import ndtri
from compute_R48_finite_electrodes import matrices
P=Path(__file__).resolve().parent

def smoothstep(x):
 x=np.clip(x,0.,1.)
 return x*x*(3-2*x)

def pickup(theta,z):
 theta=(theta+np.pi)%(2*np.pi)-np.pi
 # inner-cylinder θ 5.5deg transition, z 50nm transition at each edge
 angle=np.maximum(0.,np.pi/6-np.abs(theta))
 h=np.maximum(0.,.5-np.abs(z))
 return smoothstep(angle/0.10)*smoothstep(h/.05)

def sensor(nr,nt,nz):
 rr,tt,zz,ap,am,az,B,ir2=matrices(nr,nt,nz)
 w=np.zeros((nr,nt,nz))
 for kk,z in enumerate(zz):w[0,:,kk]=pickup(tt,z)
 wh=np.fft.fft(w,axis=1)
 for m in range(nt):
  lam=(2*np.sin(np.pi*m/nt)/(2*np.pi/nt))**2
  A=B+diags(lam*ir2)
  rhs=np.zeros((nr-2,nz-2),complex)
  rhs[0,:]+=am[0]*wh[0,m,1:-1]
  rhs[-1,:]+=ap[-1]*wh[-1,m,1:-1]
  rhs[:,0]+=az*wh[1:-1,m,0]
  rhs[:,-1]+=az*wh[1:-1,m,-1]
  lu=splu(A);rhs=rhs.reshape(-1)
  wh[1:-1,m,1:-1]=(lu.solve(rhs.real)+1j*lu.solve(rhs.imag)).reshape((nr-2,nz-2))
 def val(r,theta,z):
  v=0j
  for m in range(nt):
   k=m if m<=nt//2 else m-nt
   sr=RectBivariateSpline(rr,zz,wh[:,m,:].real,kx=3,ky=3)
   si=RectBivariateSpline(rr,zz,wh[:,m,:].imag,kx=3,ky=3)
   v+=(sr(r,z)[0,0]+1j*si(r,z)[0,0])*np.exp(1j*k*(theta-np.pi/nt))
  return float(v.real/nt)
 wp,wm=val(1,0,0),val(1,np.pi,0)
 contrast=abs(wp-wm)
 residual=0.01-0.0081891093626
 per=1-(1-residual/2)**(1/6)
 sigma=contrast/(2*ndtri(1-per))
 return {'grid':[nr,nt,nz], 'w_plus':wp,'w_minus':wm,
    'contrast_in_e':contrast,'sigmaQ_requirement_e_if_entire_remaining_budget_readout':sigma,
    'boundary':'smooth C1 pickup on inner r=b wall; theta ramp 0.10rad; vertical ramp 0.05a; zero elsewhere',
    'materials_sensor_and_backaction_measured':False}

if __name__=='__main__':
 rows=[]
 for g in [(42,36,19),(60,48,25),(84,72,33),(120,96,49)]:
  v=sensor(*g);rows.append(v);print('READ',g,v['contrast_in_e'],v['sigmaQ_requirement_e_if_entire_remaining_budget_readout'],flush=True)
 (P/'sensor_smooth.json').write_text(json.dumps({'results':rows},indent=2))
