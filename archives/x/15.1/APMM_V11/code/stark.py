#!/usr/bin/env python3
"""ECG BO and longitudinal polarizability curve, vibrational control in static-response approximation."""
from ecg import *
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
HBAR=.6582119569; MU=1836.15267343/2; FIELD_AU=5.14220674763e11

def main():
 p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1); rows=[]
 for R in np.unique(np.r_[np.linspace(.65,3.0,48),R0]):
  E,C,diag=ritz(p,R); ss,_,_=raw(p,p,R,-1,pairwise=True); po=p[ss>1e-10]; eo,co,od=ritz(po,R,-1); _,_,Z=raw(p,po,R,-1); d=C[:,0]@Z@co; gap=eo-E[0]; assert min(gap)>0; alpha=2*np.sum(d*d/gap)
  rows.append({'R_bohr':float(R),'E_Eh':float(E[0]),'alpha_parallel_au':float(alpha),'odd_gap_Eh':float(min(gap))}); print('curve',R, E[0],alpha,flush=True)
 with (D/'stark_curve.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 R=np.array([x['R_bohr'] for x in rows]); E=np.array([x['E_Eh'] for x in rows]); alpha=np.array([x['alpha_parallel_au'] for x in rows]); V=CubicSpline(R,E); A=CubicSpline(R,alpha)
 out=[]; traj=None
 for N,k in [(600,8),(1200,12),(2400,16)]:
  r=np.linspace(R[0],R[-1],N+2)[1:-1]; dx=r[1]-r[0]; K=1/(2*MU*dx**2); e,u=eigh_tridiagonal(2*K+V(r),np.full(N-1,-K),select='i',select_range=(0,k-1)); M=u.T@(A(r)[:,None]*u); Eev=(e-e[0])*EH; F0=.02; h=-.5*F0**2*EH; T=2*np.pi*HBAR/abs(h*M[0,1]/1.) # sin^2 envelope, cos carrier, pi area (2pi hbar/(h M))
  # Tune frequency to cancel mean differential Stark shift; sin^2 pulse average=1/2.
  omega=(Eev[1]+h*(M[1,1]-M[0,0])/2)/HBAR; delta=Eev[:,None]-Eev[None,:]; psi=np.zeros(k,complex);psi[1]=1
  def rhs(t,c):
   return -1j/HBAR*h*np.sin(np.pi*t/T)**2*(1+np.cos(omega*t))*((M*np.exp(1j*delta*t/HBAR))@c)
  sol=solve_ivp(rhs,(0,T),psi,method='DOP853',rtol=2e-10,atol=2e-12,max_step=1.5,t_eval=np.linspace(0,T,701)); assert sol.success; P=abs(sol.y)**2; traj=(sol.t,P)
  out.append({'N':N,'states':k,'vib_gap_eV':float(Eev[1]),'D0_model_eV':float((-1-e[0])*EH),'alpha01_au':float(M[0,1]),'alpha_diag_diff_au':float(M[1,1]-M[0,0]),'F0_au':F0,'peak_field_V_per_m':float(np.sqrt(2)*F0*FIELD_AU),'T_fs':float(T),'omega_rad_fs':float(omega),'F_ground':float(P[0,-1]),'leakage_retained':float(sum(P[2:,-1])),'norm_error':float(max(abs(P.sum(axis=0)-1))),'boundary_edge_weight':float(sum(u[[0,-1],0]**2))});print('pulse',out[-1],flush=True)
 result={'R_min_bohr':float(minimize_scalar(V,bounds=(1.2,1.6),method='bounded').x),'runs':out,'scope':'Finite radial Dirichlet domain, interpolated ECG BO/alpha, instantaneous second-order response, no physical field generation or ionization bound.'};(D/'stark_results.json').write_text(json.dumps(result,indent=2))
 t,P=traj;plt.figure(figsize=(6,3.3));plt.plot(t,P[0],label='v=0');plt.plot(t,P[1],label='v=1');plt.plot(t,P[2:].sum(axis=0),label='other retained states');plt.xlabel('Time (fs)');plt.ylabel('Population');plt.legend();plt.tight_layout();plt.savefig(F/'stark_control.pdf');plt.close()
if __name__=='__main__':main()
