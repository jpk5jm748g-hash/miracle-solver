#!/usr/bin/env python3
"""R12 exact derivative Hessian and relaxed Peierls-flux curvature for the
R10 local-BCS control model (NOT R09 screened Gaussian). Numerical BZ sums.
Schur formula is exact in a smooth stable stationary branch; finite differences
are an independent regression check. All values per spin-degenerate Bloch band.
"""
import json,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
ROOT=Path(__file__).resolve().parent.parent
REF=json.loads((ROOT/'results/r09_static_screen.json').read_text())
mu=REF['mu_eV'];T=300;kt=8.617333262145e-5*T;t=.8;target_gap=.09352125

def run(N=96,A_values=(0,.015,.025,.04)):
 k=2*np.pi*np.arange(N)/N;c=np.cos(k);s=np.sin(k)
 xy=-2*t*(c[:,None,None]+c[None,None,:])-mu
 u=-2*t*c[None,:,None];v=2*t*s[None,:,None]
 xi0=xy+u;E0=np.sqrt(xi0**2+target_gap**2)
 U=1/np.mean(np.tanh(E0/(2*kt))/(2*E0))
 def values(A,d,free=False):
  xi=xy+u*np.cos(A); deltas=v*np.sin(A)
  E=np.hypot(xi,d)
  fp=expit(-(E+deltas)/kt);fm=expit(-(E-deltas)/kt)
  wp=1-fp-fm;up=fp-fm
  gplus=fp*(1-fp)/kt;gminus=fm*(1-fm)/kt
  xA=-u*np.sin(A);xAA=-u*np.cos(A)
  dA=v*np.cos(A);dAA=-v*np.sin(A)
  EA=xi*xA/E;Ed=d/E
  EAA=d*d*xA*xA/E**3+xi*xAA/E
  Edd=xi*xi/E**3;EAd=-xi*d*xA/E**3
  F_d=2*d/U-np.mean(wp*Ed)
  AA=np.mean(xAA-wp*EAA+up*dAA-gplus*(EA+dA)**2-gminus*(EA-dA)**2)
  dd=2/U-np.mean(wp*Edd+(gplus+gminus)*Ed**2)
  Ad=np.mean(-wp*EAd-Ed*(gplus*(EA+dA)+gminus*(EA-dA)))
  ret={'F_delta':F_d,'AA':AA,'dd':dd,'Ad':Ad}
  if free:
   # stable log expression with logaddexp
   F=d*d/U+np.mean(xi-E-kt*(np.logaddexp(0,-(E+deltas)/kt)+np.logaddexp(0,-(E-deltas)/kt)))
   ret['F']=F
  return ret
 def gap(A):
  xi=xy+u*np.cos(A); dvec=v*np.sin(A)
  def residual(d):
   E=np.hypot(xi,d)
   w=1-expit(-(E+dvec)/kt)-expit(-(E-dvec)/kt)
   return 2*d/U-np.mean(w*d/E)
  return brentq(residual,.00001,.25,xtol=1e-12)
 out=[]
 for A in A_values:
  d=gap(A);v0=values(A,d,free=True)
  assert v0['dd']>0,('unstable gap amplitude',A)
  correction=v0['Ad']**2/v0['dd'];J=v0['AA']-correction
  h=.00025
  f0=v0['F']
  fplus=values(A+h,gap(A+h),free=True)['F'];fminus=values(A-h,gap(A-h),free=True)['F']
  diff=(fplus-2*f0+fminus)/h**2
  assert abs(J-diff)<.0001,(A,J,diff)
  out.append({'A_rad':A,'gap_eV':d,'K_frozen_per_band_eV':v0['AA'],'gap_amplitude_Hessian_eV_inverse':v0['dd'],
   'mixed_curvature':v0['Ad'],'relaxation_correction_per_band_eV':correction,
   'K_relaxed_per_band_eV':J,'K_relaxed_fd_per_band_eV':diff,'fd_difference':diff-J,
   'relaxation_fraction':correction/v0['AA']})
 return {'grid_N':N,'U_local_eV':U,'T_K':T,'gap_at_zero_flux_eV':target_gap,'three_band_multiplier':3,
     'branches':out,'interpretation':'Self-consistent gap AMPLITUDE relaxation on the same tight-binding three-band BCS comparator as R10. Not the R09 electron-ion Gaussian screening, not a calculation of all collective/gauge vertex modes.'}

if __name__=='__main__':
 rows=[]
 for n in (64,96,128):
  rows.append(run(n))
  (ROOT/'results/r12_twist_response.json').write_text(json.dumps(rows,indent=2))
  print('FINISHED N',n,flush=True)
 for row in rows:
  print('GRID',row['grid_N'],'U',row['U_local_eV']);
  for x in row['branches']:
   print('A',x['A_rad'],'Gap',round(x['gap_eV'],8),'Kfixed',round(x['K_frozen_per_band_eV'],9),'relaxed',round(x['K_relaxed_per_band_eV'],9),'corr',round(x['relaxation_correction_per_band_eV'],9),'FDdelta',x['fd_difference'],flush=True)
 (ROOT/'results/r12_twist_response.json').write_text(json.dumps(rows,indent=2))
