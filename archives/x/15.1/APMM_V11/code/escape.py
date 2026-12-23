#!/usr/bin/env python3
"""Open-boundary two-electron 1D soft-Coulomb sensitivity test, NOT 3D H2."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json
from scipy.fft import fft2,ifft2,fftfreq
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';AUFS=.024188843265857;R=1.4011;omega=.516291/27.211386245988/2

def run(N,L,dt,amp):
 dx=2*L/N;x=(np.arange(N)-N/2)*dx;X=x[:,None];Y=x[None,:];a=1.;vn=lambda z:-1/np.sqrt((z-R/2)**2+a*a)-1/np.sqrt((z+R/2)**2+a*a);V=vn(X)+vn(Y)+1/np.sqrt((X-Y)**2+a*a)+1/R;P=X+Y;k=2*np.pi*fftfreq(N,dx);K=(k[:,None]**2+k[None,:]**2)/2
 psi=np.exp(-.5*(X*X+Y*Y));psi/=np.linalg.norm(psi);tau=.07;vt=np.exp(-tau*V/2);kt=np.exp(-tau*K)
 for j in range(650):
  psi=vt*ifft2(kt*fft2(vt*psi));psi/=np.linalg.norm(psi)
 energy=float(np.real(np.vdot(psi,V*psi+ifft2(K*fft2(psi)))));g=psi.copy();W=.15*(np.maximum(abs(X)-.68*L,0)**2+np.maximum(abs(Y)-.68*L,0)**2)/(.32*L)**2;T=4*2*np.pi/omega;steps=int(np.ceil(T/dt));dt=T/steps;kin=np.exp(-1j*dt*K);cap=np.exp(-dt*W/2);base=np.exp(-.5j*dt*V);ledger=0.;maxouter=0.;maxnormerr=0.
 for j in range(steps):
  t=(j+.5)*dt;F=amp*np.sin(np.pi*t/T)**2*np.cos(omega*t);v=base*np.exp(-.5j*dt*F*P);before=float(np.vdot(psi,psi).real);psi=cap*psi;ledger+=before-float(np.vdot(psi,psi).real);psi=v*ifft2(kin*fft2(v*psi));before=float(np.vdot(psi,psi).real);psi=cap*psi;ledger+=before-float(np.vdot(psi,psi).real)
  if j%100==0 or j==steps-1:maxouter=max(maxouter,float(np.sum(abs(psi[(abs(X)>.6*L)|(abs(Y)>.6*L)])**2)))
 loss=1-float(np.vdot(psi,psi).real);return dict(N=N,L_bohr=L,dx_bohr=dx,dt_au=dt,field_au=amp,T_fs=T*AUFS,softening_bohr=a,initial_energy_Eh=energy,absorber_loss=loss,absorber_ledger=ledger,ledger_discrepancy=abs(loss-ledger),final_ground_population=float(abs(np.vdot(g,psi))**2),max_sampled_exterior_probability=maxouter)
def main():
 out=[]
 for N,L,dt,F in [(128,24,.25,0.),(128,24,.25,.0282842712475),(160,30,.25,.0282842712475),(160,30,.125,.0282842712475),(192,30,.25,.0282842712475)]:
  a=run(N,L,dt,F);out.append(a);print(a,flush=True);(D/'escape_results.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
