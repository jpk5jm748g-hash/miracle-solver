"""Exact separated heat profiles for a declared 3-D periodic slab.
Not a real open-facet or package FEM solver. Frozen archived heat powers only.
"""
import json,itertools,numpy as np
from scipy.constants import c,mu_0,epsilon_0
from scipy.special import ndtri
from scipy.integrate import quad
from r3 import D
from r5_ports import W,TACT,LZ,NR

def profile(z,lam,a,kz,rb):
 # response to unit volumetric source in W/m^3, including both Robin interfaces.
 if lam==0:return (a*a-z*z)/(2*kz)+rb*a
 # stable ratios to cosh(lam*a)
 x=lam*a;u=lam*np.abs(z);ratio=np.exp(u-x)*(1+np.exp(-2*u))/(1+np.exp(-2*x));den=1+rb*kz*lam*np.tanh(x)
 return (1-ratio/den)/(kz*lam*lam)

def peak(H,kz,kp,rb,f,b,m):
 a=TACT/2;q0=H/(W*LZ*TACT);modes=[(0,0,1),(1,0,f),(0,m,f*b),(1,m,f*b)]
 lam=lambda i,j:np.sqrt(kp/kz*((2*np.pi*i/W)**2+(2*np.pi*j/LZ)**2))
 temp=lambda x,y,z:q0*sum(w*np.cos(2*np.pi*i*x/W)*np.cos(2*np.pi*j*y/LZ)*profile(z,lam(i,j),a,kz,rb) for i,j,w in modes)
 base=q0*profile(0,0,a,kz,rb);p=temp(0,0,0);avg=q0*(a*a/(3*kz)+rb*a)
 # average face flux equals mean mode; all nonconstant Fourier modes integrate to zero.
 Pboundary=2*W*LZ*q0*profile(a,0,a,kz,rb)/rb
 # Independent midpoint-rule integration on a grid exactly resolving nonzero harmonics.
 xx=(np.arange(64)+.5)/64*W-W/2;yy=(np.arange(128)+.5)/128*LZ-LZ/2
 face=q0*sum(w*np.cos(2*np.pi*i*xx[:,None]/W)*np.cos(2*np.pi*j*yy[None,:]/LZ)*profile(a,lam(i,j),a,kz,rb) for i,j,w in modes)
 flux_num=2*W*LZ*face.mean()/rb
 return dict(heat_W=H,kz=kz,kp=kp,rb=rb,optical_shape_fraction=f,longitudinal_contrast=b,mode=m,uniform_peak_rise_K=base,spatial_peak_rise_K=p,mean_rise_K=avg,hotspot_penalty_K=p-base,peak_resistance_KW=p/H,boundary_balance_W=abs(Pboundary-H),quadrature_balance_W=abs(flux_num-H),min_source_ratio=1-f,center_profile=[float(temp(x,0,0)) for x in np.linspace(-W/2,W/2,121)])

def vector_budget(freq,k,sigma):
 # PEC TE10 mode first-order Leontovich correction, SI.
 # propagation axis y, growth-direction E_z; do not substitute for open 3-D lossy Maxwell.
 om=2*np.pi*freq;beta=np.sqrt((NR*om/c)**2-(np.pi/W)**2);Rs=np.sqrt(np.pi*freq*mu_0/sigma)
 a_tb=Rs*2*(NR*om/c)**2/(om*mu_0*beta*TACT)
 a_side=Rs*4*(np.pi/W)**2/(om*mu_0*beta*W)
 return dict(freq_THz=freq/1e12,sigma_Sm=sigma,beta_m=beta,top_bottom_cm=a_tb/100,sidewall_cm=a_side/100,total_cm=(a_tb+a_side)/100,sidewall_fraction=a_side/(a_tb+a_side),material_equivalent_loss_cm=(a_tb+a_side)*beta/(NR*om/c)/100)

if __name__=='__main__':
 r=next(v for v in json.loads((D/'r5_ports.json').read_text()) if v['barrier_um']==4.0)
 heat=[peak(v['root']['heat_W'],v['k'],kp,v['rb'],f,.5,m) for v,kp,f,m in itertools.product(r['roots'],[6.,20.,60.],[.25,.5,1.],[1,24])]
 vb=[vector_budget(f*1e12,0,s) for f,s in itertools.product([4.0,4.04682,4.08],[1e7,2e7,4.1e7])]
 # Relative Gaussian error vector: arbitrary dependence, centered normal marginals.
 qual=[]
 for delta in [.01,.025,.05,.10]:
  for m in [5,22]:
   sig=delta/ndtri(1-.01/(2*m));qual.append(dict(delta=delta,coordinates=m,required_marginal_sigma_max=sig,yield_lower=.99))
 (D/'r8_spatial.json').write_text(json.dumps(dict(thermal=heat,vector=vb,gaussian_yield=qual),indent=2));print('hotspots',min(r['hotspot_penalty_K'] for r in heat),max(r['hotspot_penalty_K'] for r in heat),'res',max(r['quadrature_balance_W'] for r in heat));print('vector',vb[4]);print('yield',qual)
