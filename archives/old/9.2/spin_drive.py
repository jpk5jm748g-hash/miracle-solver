import numpy as np, json
from scipy.integrate import solve_ivp,quad
from scipy.special import erf
# Gaussian resonant pi pulse, truncated at +/-4 sigma. Frequencies in MHz, time ns.
# Use fixed 5 MHz peak, solve duration exactly by area. Rotating-wave Hamiltonian.
peak=2*np.pi*5e-3; sigma=np.pi/(peak*np.sqrt(2*np.pi)*erf(4/np.sqrt(2))); T=8*sigma
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1,-1]);out=[]
for df in [0,20,40,80,100]:
 def f(t,u):
  h=(2*np.pi*df*1e-3*Z+peak*np.exp(-.5*((t-4*sigma)/sigma)**2)*X)/2
  return (-1j*h@u.reshape(2,2)).ravel()
 U=solve_ivp(f,(0,T),np.eye(2,dtype=complex).ravel(),rtol=1e-11,atol=1e-13,method='DOP853').y[:,-1].reshape(2,2);p=abs(U[1,0])**2
 # Remove known free Z rotation, but residual ac-Stark phase is not removed here.
 Urot=np.diag(np.exp(1j*np.array([1,-1])*np.pi*df*1e-3*T))@U
 phase=float(np.angle(Urot[0,0]/Urot[1,1])) if df else 0
 out.append(dict(detuning_MHz=df,transition_probability=float(p),residual_relative_phase_rad=phase,norm_error=float(np.linalg.norm(U.conj().T@U-np.eye(2),2))))
json.dump(dict(peak_Rabi_MHz=5,sigma_ns=sigma,pulse_duration_ns=T,results=out,scope='RWA two-level phenomenological drive; actual micromagnet gradient and calibration not modeled'),open('spin_results.json','w'),indent=2);print(out)
