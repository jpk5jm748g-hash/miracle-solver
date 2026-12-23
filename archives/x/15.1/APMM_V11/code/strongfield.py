#!/usr/bin/env python3
"""Parity-resolved H2 field response and full V2 waveform in finite ECG space."""
from ecg import *
from chirp import setup
AUFS=.024188843265857

def operators(R):
 p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1);ss,_,_=raw(p,p,R,-1,pairwise=True);q=p[ss>1e-10];ee,ce,_=ritz(p,R);eo,co,_=ritz(q,R,-1);_,_,Z=raw(p,q,R,-1);return ee,eo,ce.T@Z@co

def pulse_params():
 j=json.loads((D/'chirp_results.json').read_text())['runs'][-1];r,K,V,A,e,u,E,M=setup(j['N'],j['k']);F0=j['F0_au'];h=-.5*F0**2*EH;T=j['T_fs'];pars=j['pars'];dc=h*(M[1,1]-M[0,0]);dd=pars[1]*abs(h*M[0,1]);det=pars[2]*abs(h*M[0,1]);HBAR=.6582119569
 def field(t):
  x=np.pi*t/T;I1=t/2-T*np.sin(2*x)/(4*np.pi);I2=3*t/8-T*np.sin(2*x)/(4*np.pi)+T*np.sin(4*x)/(32*np.pi);phase=(E[1]*t+dc*I1+dd*I2+det*t)/HBAR;return np.sqrt(2)*F0*np.sin(x)*np.cos(phase/2)
 return T,field

def run(ee,eo,Z,n,dt_fs,T,field):
 E=np.r_[ee[:n],eo[:n]]-ee[0];D0=np.zeros((2*n,2*n));D0[:n,n:]=Z[:n,:n];D0[n:,:n]=Z[:n,:n].T;d,U=la.eigh(D0);steps=int(np.ceil(T/dt_fs));dt=T/steps;phase=np.exp(-.5j*dt/AUFS*E);psi=np.zeros(2*n,complex);psi[0]=1;minp=1.;maxodd=0.;maxinst=0.;rows=[];maxnorm=0.;peak=0.
 # Compare to instantaneous electronic ground on sampled times; not a continuum statement.
 for j in range(steps):
  Fv=field((j+.5)*dt);peak=max(peak,abs(Fv));psi=phase*(U@(np.exp(-1j*dt/AUFS*Fv*d)*(U.T@(phase*psi))));p=abs(psi[0])**2;minp=min(minp,p);maxodd=max(maxodd,float(sum(abs(psi[n:])**2)))
  if j%max(1,steps//500)==0 or j==steps-1:
   ev,v=la.eigh(np.diag(E)+field((j+1)*dt)*D0,subset_by_index=[0,0]);loss=max(0.,1-abs(v[:,0]@psi)**2);maxinst=max(maxinst,loss);maxnorm=max(maxnorm,abs(np.vdot(psi,psi)-1));rows.append(((j+1)*dt,field((j+1)*dt),p,loss))
 return dict(states=2*n,dt_fs=dt,final_ground_probability=float(abs(psi[0])**2),minimum_field_free_ground_probability=float(minp),max_odd_population=maxodd,max_sampled_instantaneous_ground_deficit=float(maxinst),max_sampled_norm_error=float(maxnorm),peak_field_au=float(peak)),np.array(rows)

def main():
 ee,eo,Z=operators(R0);n=len(ee);m=len(eo);H=np.diag(np.r_[ee,eo]);dip=np.zeros_like(H);dip[:n,n:]=Z;dip[n:,:n]=Z.T;alpha=2*np.sum(Z[0]**2/(eo-ee[0]));static=[]
 for Fv in [.0025,.005,.01,.015,.02,.0282842712475]:
  ev=la.eigh(H+Fv*dip,subset_by_index=[0,0],eigvals_only=True)[0];exact=ev-ee[0];quadratic=-.5*alpha*Fv**2;static.append(dict(field_au=Fv,finite_Ritz_shift_Eh=float(exact),quadratic_shift_Eh=float(quadratic),deviation_eV=float((exact-quadratic)*EH),relative_deviation=float(abs(exact-quadratic)/abs(exact))));print('static',static[-1],flush=True)
 T,field=pulse_params();runs=[]
 for n,dt in [(8,.02),(16,.02),(24,.02),(24,.01),(24,.005)]:
  a,rows=run(ee,eo,Z,n,dt,T,field);runs.append(a);print('dynamic',a,flush=True)
 np.savetxt(D/'field_trajectory.csv',rows,delimiter=',',header='time_fs,field_au,field_free_ground_probability,instantaneous_ground_deficit',comments='');(D/'field_results.json').write_text(json.dumps(dict(full_ECG_dimension=len(ee)+len(eo),T_fs=T,static=static,dynamic=runs),indent=2));plt.figure(figsize=(6.2,3.5));plt.plot(rows[:,0],1-rows[:,2],label='Field-free ground deficit');plt.plot(rows[:,0],rows[:,3],label='Instantaneous ground deficit');plt.xlabel('Time (fs)');plt.ylabel('Electronic population deficit');plt.legend();plt.tight_layout();plt.savefig(F/'field_dynamics.pdf');plt.close()
if __name__=='__main__':main()
