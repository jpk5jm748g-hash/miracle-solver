#!/usr/bin/env python3
"""R09: full 3D momentum-grid screened phonon kernel via imaginary-time FFT.
Evaluates the *first-frequency Rayleigh quotient* under the R08 frozen-normal-Z ansatz;
not the full dressed self-consistent Migdal-Eliashberg system.
"""
import json,time,math
import numpy as np
from scipy.special import expit
from scipy.fft import fftn,ifftn
from numpy.polynomial.legendre import leggauss
from pathlib import Path
BASE=Path(__file__).resolve().parent.parent;RES=BASE/'results';RES.mkdir(exist_ok=True)
B=3;hop=.8;KT=300*8.617333262145e-5;beta=1/KT
Om=.112;lam=5.2;sx=.4;sp=2.6;nu=2*math.pi*KT
qref=json.loads((RES/'r09_static_screen.json').read_text());mu=qref['mu_eV'];NF=qref['NF_eV_inverse']

def test(N=48,nt=120,extra=False):
 k=2*np.pi*np.arange(N)/N-np.pi
 eb=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
 ff=expit(-beta*eb);gg=ff*(1-ff)/KT
 normN=gg.mean(); w_theta=gg/normN
 E=np.broadcast_to(eb,(N,N,N))
 # q-grid on reduced theta torus (theta_x=4kx). Full physical torus has 4 copies.
 t,wgl=leggauss(nt);tau=(t+1)*beta/4;wt=wgl*beta/4
 chi0=np.zeros_like(E);chin=np.zeros_like(E)
 st=time.time()
 for val,weight in zip(tau,wt):
  AA=expit(-beta*E)*np.exp(val*E)
  BB=expit(beta*E)*np.exp(-val*E)
  corr=ifftn(np.conj(fftn(AA))*fftn(BB)).real/(N**3)
  # pair identity C_q(tau)=C_q(beta-tau) for centrosymmetric noninteracting band.
  chi0 += (2*B)*2*weight*corr
  chin += (2*B)*2*weight*math.cos(nu*val)*corr
 # due to index centering shift (k=-pi..pi), FFT correlation q index is 0..N-1.
 first=(chi0[0,0,0],chin[0,0,0]); cgap=chi0-chin
 # Gaussian heat kernel on full physical qx grid (4N) x q_y (N) x q_z (N).
 ix=2*np.pi*np.arange(4*N)/(4*N)
 iy=2*np.pi*np.arange(N)/N
 def th(qq,ss):
  ret=np.ones_like(qq,dtype=float)
  for n in range(1,max(25,math.ceil(16/ss))):ret+=2*np.exp(-.5*(ss*n)**2)*np.cos(n*qq)
  return ret
 Hx=th(ix,sx);Hy=th(iy,sp)
 H=Hx[:,None,None]*Hy[None,:,None]*Hy[None,None,:]
 # q_theta =4 q_phys: repeating chi(qtheta) 4 times maps correctly
 c0=np.tile(chi0,(4,1,1));c1=np.tile(chin,(4,1,1));delta=np.maximum(0,c0-c1)
 L0=lam*H
 L1ref=lam*H*Om*Om/(nu*nu+Om*Om)
 L1dyn=lam*H*Om*Om/(nu*nu+Om*Om+Om*Om*lam*H/NF*delta)
 # w is q-periodic under x pi/2, so full k grid repeats N theta samples 4 times.
 w=np.tile(w_theta,(4,1,1));ux=np.cos(ix)[:,None,None];u=np.broadcast_to(ux,w.shape)
 wu=w*u
 # normalized group convolution
 def bilinear(K):
  convol=ifftn(fftn(wu)*fftn(K)).real/np.prod(wu.shape)
  return float(np.mean(wu*convol))
 A0=bilinear(L0);Aref=bilinear(L1ref);Adyn=bilinear(L1dyn)
 convC=ifftn(fftn(w)*fftn(H)).real/np.prod(wu.shape)
 den=float(np.mean(w*u*u*(1+lam*convC)))
 quot_ref=(A0+Aref)/den;quot_dyn=(A0+Adyn)/den
 # Normal static ward eps cos4kx first-mode exact symmetry maintained on 4N.
 return {'N_theta':N,'N_physical_x':4*N,'nt_gauss':nt,
    'runtime_sec':time.time()-st,'chi0_forward':float(first[0]),'chi_nu_forward':float(first[1]),
    'chi0_theory_N':float(2*B*gg.mean()),'chi_static_min':float(chi0.min()),'chi_gap_min':float(cgap.min()),
    'chi_gap_max':float(cgap.max()),'Hminimum':float(H.min()),
    'first_block_static_num':A0,'reference_dynamical_num':Aref,
    'dressed_dynamical_num':Adyn,'Z_denominator':den,
    'reference_first_rayleigh':quot_ref,'dressed_first_rayleigh':quot_dyn,
    'dynamic_loss_in_quotient':quot_ref-quot_dyn,
    'cert_ref_analytic':math.exp(-.5*sx*sx)*lam*(1+Om*Om/(Om*Om+nu*nu))/(1+lam),
    'warning':'Finite q,k grid; Z_n frozen at R08 static reference; not a full Nambu self-consistent solution.'}

if __name__ == "__main__":
    vals=[]
    for n,nt in [(24,96),(32,128),(48,160),(64,192),(96,224)]:
     start=time.time();v=test(n,nt);vals.append(v)
     print('N=',n,'nt=',nt,'ref=',v['reference_first_rayleigh'],'dyn=',v['dressed_first_rayleigh'],
           'chi0=',v['chi0_forward'],'chidyn=',v['chi_nu_forward'],'t=',round(time.time()-start,2),flush=True)
    (RES/'r09_full_grid_pairing.json').write_text(json.dumps({'method':'Imaginary-time FFT exact finite mesh bubble; 4N x N x N periodic Gaussian full momentum pairing Rayleigh',
        'grid_runs':vals,'scope':'Finite-grid first-block diagnostic only. Inference of full Tc not authorized.'},indent=2))
