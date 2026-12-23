#!/usr/bin/env python3
"""R23 300K 3D full electron-phonon Gibbs spectral computation inside boson N_total <= M.
No phonon vacuum projection. Truncated Hilbert space is diagonalized by sparse Lanczos.
Thermal trace tail bound is exact for the finite matrix assuming first k ordered eigenvalues;
infinite phonon cutoff is NOT certified. Nonzero flux probes persistent-current curvature,
NOT a bulk Meissner kernel.
"""
import json,argparse,math,time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh
from scipy.constants import Boltzmann, elementary_charge
from r23_mobius_3d_cluster import system,NO
BASE=Path(__file__).resolve().parent.parent
THETA=Boltzmann*300/elementary_charge
BETA=1/THETA

def calculate(M,k=22,flux=0.0):
    tic=time.monotonic();H,Ns=system(flux,M);D=H.shape[0]
    vals,vec=eigsh(H,k=k,which='SA',tol=3e-10,maxiter=15000)
    order=np.argsort(vals);vals=vals[order];vec=vec[:,order]
    z=np.exp(-(vals-vals[0])/THETA)
    zk=float(sum(z))
    # all omitted finite-cutoff eigenvalues >= kth computed eigenvalue
    tail_upper=(D-k)*math.exp(-(vals[-1]-vals[0])/THETA)/zk
    p=z/zk
    NB=len(Ns)
    P=np.zeros((NO,NO),dtype=complex)
    nb=0.
    for j in range(k):
       state=vec[:,j].reshape(NO,NO,NB)
       pair=np.array([state[i,i,:] for i in range(NO)])
       P+=p[j]*(pair.conj()@pair.T)
       occ=np.sum(abs(state)**2,axis=(0,1))
       nb+=p[j]*float(occ@Ns)
    spectrum=np.linalg.eigvalsh(P)
    resid=np.linalg.norm(H@vec-vec*vals,axis=0)
    return dict(M=M,flux=flux,dimension=D,number_lowest_eigenvalues=k,
      energy_min_eV=float(vals[0]),energy_kminus1_minus_e0_eV=float(vals[-1]-vals[0]),
      Z_computed_shifted=zk,missing_thermal_weight_upper_within_cutoff=float(tail_upper),
      free_energy_low_spectrum_eV=float(vals[0]-THETA*math.log(zk)),
      free_energy_full_finite_matrix_error_upper_eV=float(THETA*math.log1p(tail_upper)),
      pair_matrix_lambda_max_low_spectrum=float(spectrum[-1]),
      pair_matrix_eigenvalue_absolute_error_upper_within_cutoff=float(tail_upper/(1+tail_upper)),
      pair_trace_low_spectrum=float(np.trace(P).real),mean_phonon_number_low_spectrum=float(nb),
      largest_eigensolver_residual_eV=float(max(resid)),runtime_s=time.monotonic()-tic)

def main():
  a=argparse.ArgumentParser();a.add_argument('--M',type=int,default=3);a.add_argument('--k',type=int,default=22)
  a.add_argument('--flux',type=float,default=.04);args=a.parse_args()
  rows=[]
  for phi in (0.,args.flux):
     out=calculate(args.M,args.k,phi);rows.append(out);print('Thermal Gibbs',json.dumps(out,indent=2),flush=True)
  a,b=rows;h=args.flux
  sec=2*(b['free_energy_low_spectrum_eV']-a['free_energy_low_spectrum_eV'])/(h*h)
  secerr=2*(a['free_energy_full_finite_matrix_error_upper_eV']+b['free_energy_full_finite_matrix_error_upper_eV'])/(h*h)
  data={'phonon_Nmax':args.M,'flux':h,'T_K':300,'kBT_eV':THETA,'rows':rows,'flux_secant_curvature_eV':sec,
        'secant_curvature_missing_low_energy_level_error_upper_eV':secerr,
        'interpretation':'F(phi)=F(-phi) by time reversal at zero magnetic Zeeman field. Secant not zero-field 2nd derivative, nor bulk Meissner stiffness; oscillator N_total<=M is unvalidated for infinite Fock.'}
  p=BASE/f'results/r23_3d_thermal_M{args.M}.json'
  p.write_text(json.dumps(data,indent=2)); print('SECANT',sec,'ERROR upper finite Hilbert',secerr,flush=True)
if __name__=='__main__':main()
