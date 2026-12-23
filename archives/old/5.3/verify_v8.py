"""V8 exact bound checks and floating-point stationary forced GP illustrations.
No specialized solver. Proofs are in the integrated manuscript.
"""
import json, csv, platform
from fractions import Fraction as F
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
# Exact arithmetic on the previously certified fixed-wavenumber Kelvin branch.
c=json.loads((P/'overlap_v6.json').read_text())['gaps'][0]
k=F(c['k']); s=k*k; hi=F(c['hi']); om=F(164,1000); sm=F(103,1000)
assert s>sm and hi<om
assert (sm+1)**2>1+om**2
assert om**2<sm*(sm+2)
gap=sm-om*om/2-F(12,404)
assert gap>F(59,1000)
# Algebraic leading stationary high-mode flux coefficient, g=gamma=1.
mass=F(1,16*65)+F(1,8*17)
flux=2*(F(9,16*65)+F(5,8*17))
assert 27*F(1,16)**2<F(1,8)
rows=[]
for N in (32,64,128):
 x=np.arange(N)*2*np.pi/N
 q=np.fft.fftfreq(N,1/N); k2=q[:,None]**2+q[None,:]**2
 H=k2>1; inv=np.zeros((N,N),complex);inv[H]=1/(k2[H]-1-1j)
 u0=np.sin(x[:,None])+1j*np.sin(x[None,:])
 for amp in (1/16,1/32,1/64):
  v=amp*u0; w=np.zeros_like(v)
  for it in range(100):
   u=v+w; new=np.fft.ifft2(-inv*np.fft.fft2(abs(u)**2*u))
   if np.max(abs(new-w))<1e-16: w=new;break
   w=new
  u=v+w; wh=np.fft.fft2(w)/N**2; uh=np.fft.fft2(u)/N**2
  nh=np.fft.fft2(abs(u)**2*u)/N**2
  r=(k2-1-1j)*wh+nh*H
  transfer=2*np.real(np.sum(k2*np.conj(wh)*(-1j*nh)))
  sink=2*np.sum(k2*abs(wh)**2)
  nodal=max(abs(u[i,j]) for i in (0,N//2) for j in (0,N//2))
  # Force is determined by the exact low-mode ledger (illustrative numerical version).
  force=-((k2-1)*uh+nh)*(~H)
  # Physical bare energy H0= <|grad u|^2 + |u|^4/2>.
  baregrad=k2*uh+nh
  bare_input=2*np.real(np.vdot(baregrad,-1j*force))
  bare_sink=2*np.real(np.vdot(baregrad,wh))
  rows.append(dict(N=N,amplitude=amp,iterations=it+1,high_residual_l2=float(np.linalg.norm(r)),
      kinetic_flux=float(transfer),kinetic_sink=float(sink),flux_ratio=float(sink/(float(flux)*amp**6)),
      bare_input=float(bare_input),bare_sink=float(bare_sink),nodal_residual=float(nodal)))
  assert sink>0 and abs(transfer-sink)<1e-15 and abs(bare_input-bare_sink)<1e-15
  assert np.linalg.norm(r)<1e-12 and nodal<1e-12
with (P/'forced_gp_v8.csv').open('w') as f:
 wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
res=dict(exact=dict(k=str(k),s=str(s),s_decimal=float(s),finite_upper=str(hi),finite_upper_decimal=float(hi),
  uniform_tail_gap_lower=str(gap),uniform_tail_gap_lower_decimal=float(gap),
  acoustic_threshold=float(np.sqrt(float(s*(s+2)))),mass_coefficient=str(mass),flux_coefficient=str(flux),flux_coefficient_decimal=float(flux)),
  numerical=dict(max_residual=max(r['high_residual_l2'] for r in rows),max_flux_balance=max(abs(r['kinetic_flux']-r['kinetic_sink']) for r in rows),max_bare_balance=max(abs(r['bare_input']-r['bare_sink']) for r in rows),rows=rows),versions=dict(python=platform.python_version(),numpy=np.__version__))
(P/'results_v8.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
