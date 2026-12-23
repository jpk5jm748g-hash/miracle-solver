#!/usr/bin/env python3
"""Exact commutation and bound certification in J-invariant 12/16/20 angular Galerkin sections.
The analytic result is on infinite l2(Z); truncation numerical cross-check only.
"""
import json
import numpy as np
from scipy.linalg import expm
from scipy.constants import hbar, electron_mass, e, epsilon_0, pi
from pathlib import Path
P=Path(__file__).resolve().parent
D=json.loads((P/'quantum_projected.json').read_text())
coef={int(k):float(v) for k,v in D['coulomb_harmonics_dimless'].items()}
Ec=e*e/(4*pi*epsilon_0*1e-6)
w=hbar/(electron_mass*(20e-6)**2)

ops=[]
for M in (5,7,9):
   ns=np.arange(-M-1,M+1);dim=len(ns)
   J=np.zeros((dim,dim));J[np.arange(dim),np.arange(dim)[::-1]]=1
   H0=np.diag(ns*(ns+1)/2.)
   B=np.zeros((dim,dim))
   for i,n in enumerate(ns):
     for j,m in enumerate(ns):
       d=abs(int(n-m))
       B[i,j]=(Ec/(hbar*w))*coef.get(d,0.)/2
   assert np.max(abs(H0-J@H0@J))==0
   assert np.max(abs(B-J@B@J))==0
   idx=lambda n:np.where(ns==n)[0][0]
   code=[idx(-1),idx(0),idx(1)]
   outside=[k for k in range(dim) if k not in code]
   target=np.eye(dim,dtype=complex)
   C=expm(-1j*pi/4*np.array([[0,0,0],[0,0,1],[0,1,0]]))
   target[np.ix_(code,code)]=C
   for tag,controls,T in [('bounded_16pi',json.loads((P/'screened_control.json').read_text())['results'][-1]['control_segment_f'],32*pi),
                          ('full_modal_8pi',json.loads((P/'full_modal_opt.json').read_text())['results'][0]['controls'],16*pi)]:
      U=np.eye(dim,dtype=complex)
      t=T/len(controls)
      for f in controls:U=expm(-1j*t*(H0+f*B))@U
      # global phase picked for 3-state target trace
      z=np.trace(target[np.ix_(code,code)].conj().T@U[np.ix_(code,code)])
      phase=np.angle(z)
      diff=(np.exp(-1j*phase)*U-target)[:,code]
      col_err=np.linalg.norm(diff,axis=0)
      op_err=np.linalg.norm(diff,2)
      in_code=U[np.ix_(code,code)]
      L=np.linalg.norm(U[np.ix_(outside,code)],2)
      i0=idx(0);im=idx(-1);ip=idx(1);im2=idx(-2)
      output={'cutoff_M':M,'modes':[int(x) for x in ns],'waveform':tag,
         'full_code_operator_norm_error':float(op_err),
         'full_code_column_errors':col_err.tolist(),
         'code_to_outside_operator_norm_amplitude':float(L),
         'reflection_commutator_opnorm':float(np.linalg.norm(U@J-J@U,2)),
         'prob_0_to_plus1':float(abs(U[ip,i0])**2),
         'prob_minus1_to_minus2':float(abs(U[im2,im])**2),
         'out_of_code_probability_for_input_minus1':float(sum(abs(U[i,im])**2 for i in outside)),
         'rigorous_lower_bound_any_U_commuting_J':float(np.sin(pi/8)),
         'certified_bound_observed':bool(op_err>=np.sin(pi/8)-5e-11)}
      assert output['reflection_commutator_opnorm']<3e-12
      assert output['certified_bound_observed']
      assert abs(output['prob_0_to_plus1']-output['prob_minus1_to_minus2'])<3e-12
      ops.append(output)
      print('N',dim,tag,'error',op_err,'leak',L,'P01',output['prob_0_to_plus1'],flush=True)
(P/'reflection_certificate.json').write_text(json.dumps({'theorem':'For all reflected angular spectra n(n+1)/2 and real even Fourier Coulomb V_{mn}, [J,U]=0 for arbitrary real scalar waveform; if target W(pi/4) acts on 0,1 and fixes -1, then inf_{global phase}||(U-phase W)Pcode|| >=sin(pi/8).','finite_galerkin_tests':ops},indent=2))
