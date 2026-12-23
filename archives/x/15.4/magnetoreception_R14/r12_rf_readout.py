"""Uniform-phase RF second-order resolvent and reduced readout simulation.
The remainder bound is analytic, not a native protein validation.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json, math, time
from scipy import sparse as sp
from scipy.sparse.linalg import splu
import r6_trajectories as r6
import r5_local as r5
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
 t=time.time();M=r6.build([r6.r3.A[0]],[r6.r3.B[0]],0);P=M['P'].toarray();E=sp.eye(36**2,format='csc',dtype=complex);Ls=[r5.liou(H.toarray(),ks,kt,True) for H,ks,kt in zip(M['H'],r6.KS,r6.KT)];A=-sp.bmat([[Ls[0]-.8*E,.3*E],[.8*E,Ls[1]-.3*E]],format='csc');V=sp.csc_matrix((r6.r3.G*(r5.S[0][0]+r5.S[1][0])-r6.GAM['N']*(r5.N[0][0]+r5.N[1][0]))/1000);Q=-1j*(sp.kron(r5.Id,V,format='csc')-sp.kron(V.T,r5.Id,format='csc'));K=sp.block_diag((Q,Q),format='csc');b=np.r_[r5.vec(P/9),np.zeros(36**2)];F=np.r_[1.2*r5.vec(P),.9*r5.vec(P)];LU=splu(A);x=LU.solve(b);q=K@x;I=sp.eye(A.shape[0],format='csc');rows=[]
 for freq in [.7,1.40125,2.8]:
  z1=splu(A+2j*np.pi*freq*I).solve(q);z2=splu(A-2j*np.pi*freq*I).solve(q);y=LU.solve(K@(z1+z2)/4);v=np.vdot(F,y);assert abs(v.imag)<1e-10
  for nT in [1,10,100]:
   amp=nT/1000; lam=2*.177*amp/.7;assert lam<1; remainder=1.2/.7*lam**4/(1-lam**2);dy=float(v.real*amp**2);rows.append(dict(frequency_MHz=freq,amplitude_nT=nT,second_order_yield_change=dy,remainder_bound=remainder,interval_analytic_plus_float_candidate=[dy-remainder,dy+remainder]))
 opt=json.load(open('r12_design_results.json'))['optical'];bb=json.load(open('r12_exact_ball.json'));signal=.25*bb['guaranteed_proxy_contrast_lower'];sigma=math.sqrt((2*opt['combined_A_sqrtHz']/opt['photocurrent_A'])**2/2+opt['drift_floor_difference']**2);rng=np.random.default_rng(12026);data=signal+rng.normal(0,sigma,100000);readout=dict(samples=len(data),seed=12026,assumed_1s_integration_per_state=True,fractional_signal=signal,noise_sd=sigma,expected_SNR=signal/sigma,simulated_mean=float(data.mean()),simulated_sd=float(data.std(ddof=1)),wrong_sign=int((data<=0).sum()),note='Synthetic Gaussian observations, not experiment; no proof of zero error.')
 out=dict(rows=rows,zero_rf_yield=float(np.vdot(F,x).real),readout=readout,runtime_s=time.time()-t);Path('r12_rf_readout.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
