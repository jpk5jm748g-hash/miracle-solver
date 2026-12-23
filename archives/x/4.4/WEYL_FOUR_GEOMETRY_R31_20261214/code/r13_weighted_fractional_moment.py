#!/usr/bin/env python3
"""R13 independent reproducibility: unique optimal fractional exponent,
anisotropic Schur contraction, fixed-energy Green-function tail union bound,
exact hopping matrices and finite-box Schur identities. Computations are
DIAGNOSTICS; analytic proof is in paper.tex (section R13).
"""
from pathlib import Path
import json, csv, math
import numpy as np
from scipy.special import gammaln, digamma, polygamma
from scipy.optimize import brentq
from scipy.linalg import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r11_strong_gaussian_localization import build_open, TX, TY, TZ
ROOT=Path(__file__).resolve().parent.parent
(ROOT/'figures').mkdir(exist_ok=True);(ROOT/'data').mkdir(exist_ok=True)

def logG(s): return -.5*s*np.log(2)+gammaln((1-s)/2)-.5*np.log(np.pi)
def G(s): return np.exp(logG(s))
def L(s): return np.log(2.)+logG(s)+np.log(4+2**(1-s))
def Lp(s):
  a=2**(1-s)
  return -.5*np.log(2)-.5*digamma((1-s)/2)-np.log(2)*a/(4+a)
def Lpp(s):
  a=2**(1-s)
  return .25*polygamma(1,(1-s)/2)+np.log(2)**2*4*a/(4+a)**2
def optimality(s):return s*Lp(s)-L(s)
def critical(s):return np.exp(L(s)/s)
def lam(s,sigma):return np.exp(L(s)-s*np.log(sigma))
def beta(s,sigma):return 2*G(s)/sigma**s

def rate_xyz(s,sigma):
  b=beta(s,sigma); k0=-np.log(lam(s,sigma))
  # choose transverse rates half of isotropic maximum; maximize z rate exactly.
  kxy=k0/2
  z=np.log((1/b - 4*np.exp(kxy))/(2**(1-s)))
  assert z>kxy>0
  lhs=b*(4*np.exp(kxy)+2**(1-s)*np.exp(z))
  assert abs(lhs-1)<5e-14
  # strict version for open contraction in finite inductive statement
  zstrict=z-1e-6
  lhss=b*(4*np.exp(kxy)+2**(1-s)*np.exp(zstrict))
  assert lhss<1
  return {'sigma_over_t':sigma,'s':s,'lambda_unweighted':lam(s,sigma),
   'kappa_iso_max':k0,'kappa_x':kxy,'kappa_y':kxy,'kappa_z_max':z,
   'kappa_z_strict':zstrict,'weighted_lambda_strict':lhss}

def box_test(shape, strength, seed):
 rng=np.random.default_rng(seed)
 n=np.prod(shape); v=rng.normal(0,strength,n)
 h=build_open(*shape,v,beta=np.pi/2)
 eye=np.eye(len(h),dtype=complex)
 errh=norm(h-h.conj().T,ord=2)
 E=.271
 Q=h-E*eye
 D=Q[2:,2:]; C=Q[:2,:2]-Q[:2,2:]@np.linalg.solve(D,Q[2:,:2])
 block=np.linalg.inv(Q)[:2,:2]
 errs=norm(block-np.linalg.inv(C))
 assert errh<1e-12 and errs<1e-9
 # Schur onsite scalar must not enter A_u.
 h2=h.copy();h2[:2,:2]+=9.125*np.eye(2)
 q2=h2-E*eye
 C2=q2[:2,:2]-q2[:2,2:]@np.linalg.solve(q2[2:,2:],q2[2:,:2])
 erre=norm(C2-C-9.125*np.eye(2))
 assert erre<1e-9
 return {'shape':shape,'sigma':strength,'seed':seed,'schur_err':float(errs),
         'onsite_independence_err':float(erre),'hermiticity_err':float(errh)}

def main():
 s=brentq(optimality,.6,.9,xtol=2e-15)
 c=critical(s)
 assert Lpp(.5)>0 and Lpp(s)>0 and Lpp(.95)>0
 assert optimality(.79833652)<0<optimality(.79833653)
 assert 106.55714<c<106.55715
 assert critical(.8)>c
 for sig in (108.,112.,128.,160.,256.,400.):assert lam(s,sig)<1
 assert max(abs(norm(t,2)-target) for t,target in [(TX,1.),(TY,1.),(TZ,.5)])<1e-12
 rates=[rate_xyz(s,sig) for sig in (108.,112.,128.,160.,256.,400.)]
 # direct union bound for fixed E and finite boxes, using exact product geometric sums
 rt=rate_xyz(s,256.)
 qx=np.exp(-rt['kappa_x']/2);qy=qx;qz=np.exp(-rt['kappa_z_strict']/2)
 N=25
 exact_xy=((1+qx)/(1-qx))*((1+qy)/(1-qy))
 exact_z=2*qz**N/(1-qz)
 bound=beta(s,256.)*exact_xy*exact_z # A=1 in units of energy^-1; t=1
 assert bound>0
 rows=[box_test(shape,200.+i*25.,913+i) for i,shape in enumerate([(3,3,3),(4,3,3),(3,4,3),(3,3,4)])]
 xx=np.geomspace(c*1.001,750,220)
 fig,axs=plt.subplots(1,2,figsize=(10.5,4.0))
 ax=axs[0]
 for sp,ls in [(.5,':'),(.8,'--'),(s,'-')]:
  label=rf'$s={sp:.6f}$' if abs(sp-s)<1e-5 else rf'$s={sp:g}$'
  ax.plot(xx,[lam(sp,j) for j in xx],ls,label=label)
 ax.axhline(1,color='black',linewidth=.8)
 ax.set_xscale('log');ax.set_ylim(0,1.5);ax.set_xlabel(r'Gaussian strength $\sigma/t$');ax.set_ylabel(r'contraction $\lambda_s$')
 ax.set_title('Optimized fractional moment');ax.grid(alpha=.18);ax.legend(fontsize=8)
 ax=axs[1]
 x2=np.geomspace(108,600,180)
 iso=[]; kz=[]
 for j in x2:
  r=rate_xyz(s,j);iso.append(r['kappa_iso_max']);kz.append(r['kappa_z_max'])
 ax.plot(x2,iso,label=r'isotropic $\kappa_0$')
 ax.plot(x2,kz,label=r'optimized longitudinal $\kappa_z$')
 ax.set_xscale('log');ax.set_xlabel(r'Gaussian strength $\sigma/t$');ax.set_ylabel('exponential Green-function decay rate')
 ax.set_title(r'Anisotropic rates ($\kappa_x=\kappa_y=\kappa_0/2$)')
 ax.grid(alpha=.18);ax.legend(fontsize=8)
 fig.tight_layout();fig.savefig(ROOT/'figures/r13_optimized_directional_bounds.png',dpi=175);plt.close(fig)
 result={'date_kst':'2026-11-20','s_opt':s,'threshold_opt_over_t':c,
   'threshold_at_s_4_5':critical(.8),'unique_minimum_test_derivative_below':optimality(.79833652),
   'unique_minimum_test_derivative_above':optimality(.79833653),
   'rate_table':rates,'fixed_energy_union_example':{'sigma_over_t':256.,'axial_separation_min':N,
    'amplitude_threshold_A':1.0,'resolvent_tail_union_upper_bound':bound,'note':'Union bound may exceed one; use min(1,bound). It is not a time-dynamics bound.'},
   'Schur_onsite_tests':rows,
   'scope':'Exact optimized fractional-moment contraction, deterministic anisotropic induction; EFC/dc uses published localization implication. Finite matrix tests are diagnostics only.'}
 (ROOT/'data/r13_verification.json').write_text(json.dumps(result,indent=2)+'\n')
 with (ROOT/'data/r13_decay_rates.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rates[0]));w.writeheader();w.writerows(rates)
 print(json.dumps({'s_opt':s,'threshold':c,'s_4_5':critical(.8),'rates_128':rates[2],
 'Schur_passes':len(rows),'union_bound_L25':bound},indent=2))
if __name__=='__main__':main()
