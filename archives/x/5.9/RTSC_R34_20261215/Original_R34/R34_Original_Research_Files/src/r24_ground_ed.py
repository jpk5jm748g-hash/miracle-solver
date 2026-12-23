#!/usr/bin/env python3
"""Verify the R24 exact ground-state factorial-tail inequality in an interacting
Holstein-Hubbard dimer (one spin-up + one spin-down, two optical oscillators).
Finite local phonon cutoff 20 is used only for numerical verification of an
analytical infinite-Fock inequality.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.sparse import kron,eye,diags
from scipy.sparse.linalg import eigsh
from r22_full_phonon_ed import electronic,oscillator
BASE=Path(__file__).resolve().parent.parent
G=.32;OMEGA=.3;T=.504

def main():
  L=20
  Hel,n0,n1,_=electronic(1,1,T)
  Q0,Q1,N=oscillator(L,OMEGA)
  I=eye(L*L,format='csr');heye=eye(4,format='csr')
  H=kron(Hel,I,format='csr')+OMEGA*kron(heye,N,format='csr')
  H+=G*kron(diags(n0,format='csr'),Q0,format='csr')+G*kron(diags(n1,format='csr'),Q1,format='csr')
  evals, v=eigsh(H,k=1,which='SA',tol=1e-12,maxiter=20000)
  state=np.reshape(v[:,0],(4,L,L))
  res=np.linalg.norm(H@v[:,0]-evals[0]*v[:,0])
  Pn=np.zeros(2*(L-1)+1)
  for i in range(L):
    for j in range(L): Pn[i+j]+=np.sum(abs(state[:,i,j])**2)
  Q=(2*G/OMEGA)**2
  rows=[]
  for m in range(1,15):
    moment=sum(p*math.factorial(n)/math.factorial(n-m) for n,p in enumerate(Pn) if n>=m)
    tail=float(Pn[m:].sum())
    bd=Q**m/math.factorial(m)
    rows.append({'m':m,'factorial_moment':float(moment),'factorial_moment_upper':Q**m,'observed_tail':tail,'tail_upper':bd})
    assert moment<=Q**m*(1+1e-10)
    assert tail<=bd*(1+1e-10)
  result={'model':'R22 original 2-site 2-electron Hubbard-Holstein with optical phonons',
          'local_boson_max_basis_states':L,'full_matrix_dimension':H.shape[0],
          'ground_eigenvalue_eV':float(evals[0]),'Ritz_residual_eV':float(res),
          'Q_upper_exact':Q,'mean_phonon_number':float(sum(Pn*np.arange(len(Pn)))),
          'phonon_sector_probs':Pn.tolist(),'bounds':rows,
          'scope':'Check of analytical infinite-Fock ground theorem by finite-cutoff ED; printed Ritz numbers are NOT directed-rounded certificates.'}
  (BASE/'results/r24_ground_ed.json').write_text(json.dumps(result,indent=2))
  print('R24_ED_PASS ground',evals[0], 'res',res,'mean N',result['mean_phonon_number'])
  for row in rows[::3]:print(row)
if __name__=='__main__':main()
