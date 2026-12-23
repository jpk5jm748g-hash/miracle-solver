import json,numpy as np
from pathlib import Path
from scipy.special import logsumexp, expit
from scipy.optimize import minimize_scalar
ref=json.loads((Path(__file__).resolve().parent.parent/'results/r09_static_screen.json').read_text())
mu=ref['mu_eV'];kt=300*8.617333262145e-5;t=.8;d0=.09352125

def run(N=96):
 k=2*np.pi*np.arange(N)/N;cx=np.cos(k)
 xy=-2*t*(cx[:,None,None]+cx[None,None,:])-mu
 # xy shape N,1,N ; y variable N
 cy=np.cos(k);sy=np.sin(k)
 xi0=xy-2*t*cy[None,:,None]
 e=np.sqrt(xi0**2+d0*d0)
 U=1/np.mean(np.tanh(e/(2*kt))/(2*e))
 def free_energy(A,d):
  # ± vector potential physically k->k±A
  # bar_xi= -2t cos k cos A ; delta=2t sin k sin A
  xi=xy-2*t*cy[None,:,None]*np.cos(A)
  delta=2*t*sy[None,:,None]*np.sin(A)
  E=np.sqrt(xi*xi+d*d)
  l=np.logaddexp(0.,-(E+delta)/kt)+np.logaddexp(0.,-(E-delta)/kt)
  return d*d/U+np.mean(xi-E-kt*l)
 def opt(A):
  x=minimize_scalar(lambda d:free_energy(A,d),bounds=(.0001,.22),method='bounded',options={'xatol':1e-13})
  return x.x,x.fun
 def hessian(A0,h=.001):
  dopt,f=opt(A0)
  def F(A,d):return free_energy(A,d)
  AA=(F(A0+h,dopt)-2*f+F(A0-h,dopt))/h**2
  dd=(F(A0,dopt+h)-2*f+F(A0,dopt-h))/h**2
  Ad=(F(A0+h,dopt+h)-F(A0+h,dopt-h)-F(A0-h,dopt+h)+F(A0-h,dopt-h))/(4*h*h)
  reduced=AA-Ad**2/dd
  dr=(opt(A0+h)[1]-2*f+opt(A0-h)[1])/h**2
  return {'A':A0,'delta_opt':dopt,'H_AA':AA,'H_DD':dd,'H_AD':Ad,'relax_correction':Ad**2/dd,'H_relaxed_schur':reduced,'H_relaxed_fd':dr,'error':abs(reduced-dr)}
 return {'N':N,'U':U,'data':[hessian(A) for A in (0,.015,.025,.04)]}
if __name__=='__main__':
 for n in [48,64,96]:
  row=run(n);print(row,flush=True)
