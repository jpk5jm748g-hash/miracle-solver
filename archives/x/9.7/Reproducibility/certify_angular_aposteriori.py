#!/usr/bin/env python3
"""A posteriori Duhamel angular-tail certificate in the finite-bandwidth Fourier model.
Integrated Frobenius residual is analytically integrated in each constant-control segment.
All *omitted* high-m Coulomb coefficients m>=12 remain a separate error, NOT set zero physically.
"""
import json,numpy as np
from pathlib import Path
from scipy.linalg import eigh
from scipy.constants import e,pi,hbar,epsilon_0,electron_mass
from optimize_R50_one_port import setup
P=Path(__file__).resolve().parent
params=json.load(open(P/'ac_control_optimized.json'))
control=np.array(params['control_nu_fraction']); T=params['T_dimless']; dt=T/len(control)
sc= e**2/(4*pi*epsilon_0*1e-6)/ (hbar * (hbar/(electron_mass*(20e-6)**2)))
C=json.load(open(P/'coulomb_common.json'))['four_over_Z_angular_Fourier_coeff']; c={int(k):float(v) for k,v in C.items()}
J=json.load(open(P/'jet_control.json')); s={2:J['sine_2_fourier_coefficient'],4:J['sine_4_fourier_coefficient'],6:J['sine_6_fourier_coefficient']};s2=s[2]

def get_coupling(ni,nj,v):
 d=int(ni-nj)
 if d==0:return 0.
 common= -sc*c.get(abs(d),0)/2 if abs(d)%2==0 else 0.
 odd=sc*c.get(abs(d),0)/2 if abs(d)%2==1 else 0.
 h=1j*v*np.sign(d)*s.get(abs(d),0)/s2 if abs(d)%2==0 else 0.
 return common+odd+h

def check(N):
 ns,H0,K,Hh,ic,Dp=setup(N)
 outside=np.r_[np.arange(ns[0]-11,ns[0]),np.arange(ns[-1]+1,ns[-1]+12)]
 O=np.zeros((len(outside),N),complex);VH=np.zeros_like(O)
 for i,m in enumerate(outside):
  for j,n in enumerate(ns):
   O[i,j]=get_coupling(m,n,0)
   VH[i,j]=get_coupling(m,n,1)-O[i,j]
 U=np.eye(N,3,dtype=complex) if False else np.eye(N,dtype=complex)[:,ic]
 resquad=0.; bound_sum=0.; max_segment_r2=0.; segmentvals=[]
 for jj,v in enumerate(control):
  eig,Q=eigh(H0+K+v*Hh)
  cs=Q.conj().T@U
  W=(O+v*VH)@Q
  gram=W.conj().T@W
  cov=cs@cs.conj().T
  dl=eig[:,None]-eig[None,:]
  phase=np.exp(0.5j*dl*dt)*np.sinc(dl*dt/(2*np.pi))*dt
  r2=float(np.real(np.sum(gram*cov.T*phase)))
  # double precision analytic cancellation may cause small negative, clamp roundoff only for positive physical integrals
  if r2<-1e-10:raise AssertionError(('negative',N,jj,r2))
  r2=max(r2,0.)
  resquad+=r2; segbound=np.sqrt(dt*r2);bound_sum+=segbound
  max_segment_r2=max(max_segment_r2,r2)
  if jj % 20==0: segmentvals.append({'segment':jj,'value_sq_int':r2})
  U=Q@(np.exp(-1j*eig*dt)[:,None]*cs)
 a={'N':N,'Tdim':T,'Nsegments':len(control),'residual_l2_time_sq':resquad,
    'bound_global_cauchy_schwarz':float(np.sqrt(T*resquad)),
    'bound_segment_cauchy_schwarz':float(bound_sum),
    'missing_high_Fourier_m_ge_12_in_real_Coulomb':'SEPARATE REQUIRED ANALYTIC TAIL',
    'zero_a_posteriori_residual_would_not_certify_3D_phonon_photon_leak':True}
 print(a,flush=True)
 return a
out={'source':'ac_control_optimized.json','basis':'Gaussian-Bessel frozen transverse, R47 annular Fourier coefficients m<=11 and R49 even harmonics m=2,4,6','results':[check(n) for n in [16,20,24,30]],'theorem':'||U_full(T)Pc-U_N(T)Pc|| <= integral ||Q H P U_N Pc||_F <= sum_j sqrt(dt integral_j ||residual||_F^2); dimensionless t=omega_* time; exact in finite-range infinite angular model.'}
(P/'ac_angular_residual.json').write_text(json.dumps(out,indent=2))
