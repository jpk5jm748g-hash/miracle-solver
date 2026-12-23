"""Independent quadrature against analytic time integral of angular boundary residual for R50 N30."""
import json,numpy as np
from pathlib import Path
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss
from optimize_R50_one_port import setup
from certify_R50_angular_aposteriori import get_coupling
P=Path(__file__).resolve().parent
params=json.load(open(P/'ac_control_optimized.json'))
controls=np.array(params['control_nu_fraction']);T=params['T_dimless'];dt=T/len(controls)
N=30; ns,H0,K,Hh,ic,Dp=setup(N)
outside=np.r_[np.arange(ns[0]-11,ns[0]),np.arange(ns[-1]+1,ns[-1]+12)]
O=np.zeros((len(outside),N),complex);VH=O.copy()
for i,m in enumerate(outside):
 for j,n in enumerate(ns):
  O[i,j]=get_coupling(m,n,0); VH[i,j]=get_coupling(m,n,1)-O[i,j]
Q=np.eye(N,dtype=complex)[:,ic]
arr=[]
x,w=leggauss(120);ts=(x+1)/2*dt; w=w*dt/2
for u in controls:
 eig,V=eigh(H0+K+u*Hh)
 coeff=V.conj().T@Q
 wmat=(O+u*VH)@V
 exp=np.exp(-1j*eig[:,None]*ts)
 flux=np.einsum('ij,jk,jl->ikl',wmat,exp,coeff,optimize=True)
 integ=float(np.dot(w,np.sum(np.abs(flux)**2,axis=(0,2))))
 arr.append(integ)
 Q=V@(np.exp(-1j*eig*dt)[:,None]*coeff)
report=json.load(open(P/'ac_angular_residual.json'))
a=[r for r in report['results'] if r['N']==N][0]
integ=sum(arr); bound=sum(np.sqrt(dt*np.maximum(0,np.array(arr))))
res={'N':N,'quadrature_points_per_segment':len(x),'quadrature_total_integral':integ,'analytic_formula_total_integral':a['residual_l2_time_sq'], 'relative_discrepancy':abs(integ-a['residual_l2_time_sq'])/a['residual_l2_time_sq'],'quad_based_sum_segment_CS':bound,'analytic_based_sum_segment_CS':a['bound_segment_cauchy_schwarz']}
(P/'ac_quad_crosscheck.json').write_text(json.dumps(res,indent=2))
print(res)
