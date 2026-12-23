#!/usr/bin/env python3
"""Constructive chirped Stark control and full finite-grid propagation cross-check."""
from stark import *
from scipy.linalg import solve_banded
from scipy.optimize import minimize
from scipy.integrate import simpson

def setup(N,k):
 a=np.genfromtxt(D/'stark_curve.csv',delimiter=',',names=True); R=a['R_bohr']; V=CubicSpline(R,a['E_Eh']); A=CubicSpline(R,a['alpha_parallel_au']);r=np.linspace(R[0],R[-1],N+2)[1:-1];dx=r[1]-r[0];K=1/(2*MU*dx**2);e,u=eigh_tridiagonal(2*K+V(r),np.full(N-1,-K),select='i',select_range=(0,k-1)); M=u.T@(A(r)[:,None]*u);E=(e-e[0])*EH;return r,K,V(r),A(r),e,u,E,M

def pulse(N,k,F0,pars,rtol=2e-8,ret=False):
 r,K,V,A,e,u,E,M=setup(N,k);h=-.5*F0**2*EH; T=2*np.pi*HBAR/abs(h*M[0,1])*pars[0]; dc=h*(M[1,1]-M[0,0]); dd=pars[1]*abs(h*M[0,1]); det=pars[2]*abs(h*M[0,1]); delta=E[:,None]-E[None,:]; psi=np.zeros(k,complex);psi[1]=1
 def waveform(t):
  x=np.pi*t/T; env=np.sin(x)**2; I1=t/2-T*np.sin(2*x)/(4*np.pi); I2=3*t/8-T*np.sin(2*x)/(4*np.pi)+T*np.sin(4*x)/(32*np.pi);phase=(E[1]*t+dc*I1+dd*I2+det*t)/HBAR;return env*(1+np.cos(phase))
 def rhs(t,c):return -1j/HBAR*h*waveform(t)*((M*np.exp(1j*delta*t/HBAR))@c)
 sol=solve_ivp(rhs,(0,T),psi,method='DOP853',rtol=rtol,atol=rtol*.01,max_step=2,t_eval=np.linspace(0,T,2001) if ret else [T]); assert sol.success; P=abs(sol.y)**2
 if ret:
  # exact projected-state Duhamel residual integrand (floating quadrature), not interval enclosure.
  QAP=A[:,None]*u-u@M; gram=QAP.T@QAP; cs=sol.y*np.exp(-1j*E[:,None]*sol.t/HBAR); rr=np.sqrt(np.maximum(0,np.real(np.einsum('it,ij,jt->t',cs.conj(),gram,cs))))*abs(h)*waveform(sol.t)/HBAR; residual=float(simpson(rr,x=sol.t));
  return dict(N=N,k=k,F0_au=F0,pars=list(map(float,pars)),T_fs=T,F_ground=float(P[0,-1]),leakage=float(sum(P[2:,-1])),norm_error=float(max(abs(P.sum(axis=0)-1))),residual_integral_estimate=residual), (r,K,V,A,e,u,E,M,h,T,waveform,sol.t,P)
 return float(P[0,-1])

def full_grid(model,dt):
 r,K,V,A,e,u,E,M,h,T,waveform,_,_=model;n=len(r);steps=int(np.ceil(T/dt));dt=T/steps;fac=dt/(2*HBAR); off=-K*EH; diagonal=(2*K+V-e[0])*EH; psi=u[:,1].astype(complex); ab=np.zeros((3,n),complex);ab[0,1:]=ab[2,:-1]=1j*fac*off
 for j in range(steps):
  d=diagonal+h*waveform((j+.5)*dt)*A;ab[1]=1+1j*fac*d; b=(1-1j*fac*d)*psi;b[1:]-=1j*fac*off*psi[:-1];b[:-1]-=1j*fac*off*psi[1:];psi=solve_banded((1,1),ab,b,overwrite_b=True,check_finite=False)
 return {'N':n,'dt_fs':dt,'steps':steps,'F_ground':float(abs(u[:,0]@psi)**2),'norm_error':float(abs(np.vdot(psi,psi)-1))}

def main():
 F0=.02; count=0
 def cost(x):
  nonlocal count
  if not (.75<x[0]<1.3 and abs(x[1])<4 and abs(x[2])<.5):return 2
  f=pulse(600,8,F0,x);count+=1
  if count%10==0:print('opt',count,x,f,flush=True)
  return 1-f
 opt=minimize(cost,[1.,.2,0.],method='Nelder-Mead',options={'maxiter':65,'xatol':1e-4,'fatol':1e-8,'initial_simplex':[[1.,.2,0.],[1.04,.2,0.],[1.,.4,0.],[1.,.2,.04]]});print('optimal',opt.x,opt.fun,flush=True)
 out=[]
 for N,k in [(600,8),(1200,12),(2400,16),(2400,24)]:
  row,model=pulse(N,k,F0,opt.x,rtol=2e-10,ret=True);out.append(row);print('chirp',row,flush=True)
 cross=[]
 for dt in [.04,.02]:
  row=full_grid(model,dt);cross.append(row);print('full grid',row,flush=True)
 (D/'chirp_results.json').write_text(json.dumps({'optimizer_evaluations':count,'optimizer_success':bool(opt.success),'runs':out,'full_grid':cross},indent=2));t,P=model[-2:];plt.figure(figsize=(6,3.3));plt.plot(t,P[0],label='v=0');plt.plot(t,P[1],label='v=1');plt.plot(t,P[2:].sum(axis=0),label='other retained states');plt.xlabel('Time (fs)');plt.ylabel('Population');plt.legend();plt.tight_layout();plt.savefig(F/'chirp_control.pdf');plt.close()
if __name__=='__main__':main()
