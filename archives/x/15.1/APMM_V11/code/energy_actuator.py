#!/usr/bin/env python3
"""Signed work ledger and local quasi-electrostatic proton trap stability."""
from polyatomic import *
from scipy.integrate import solve_ivp

def monodromy(a,q):
 def rhs(t,y):return (np.array([[0,1],[-(a-2*q*np.cos(2*t)),0]])@y.reshape(2,2)).ravel()
 sol=solve_ivp(rhs,(0,np.pi),np.eye(2).ravel(),rtol=2e-12,atol=1e-13,method='DOP853');M=sol.y[:,-1].reshape(2,2);return dict(a=a,q=q,trace=float(np.trace(M)),det=float(np.linalg.det(M)),stable=bool(abs(np.trace(M))<2),floquet_angle=float(np.arccos(np.clip(np.trace(M)/2,-1,1))))
def main():
 arr=np.loadtxt(D/'h3_path.csv',delimiter=',',skiprows=1);runs=[]
 for T in [100,200,300,400,500,600,800,1000]:
  a=capture(arr,800,.04,T);a['ideal_net_work_recovered_eV']=-a['work_eV'];a['net_external_work_at_80pct_recovery_eV']=a['gross_positive_work_eV']-.8*a['gross_negative_work_magnitude_eV'];runs.append(a);print('energy',a,flush=True)
 kappa=.07;m=1836.15267343;Omega=.04;a=-2*kappa/(m*Omega**2);q=.45;A=q*m*Omega**2/2;trap=dict(axial_kappa_au=kappa,rf_Omega_au=Omega,rf_gradient_au=A,rf_frequency_Hz=Omega/(2*np.pi*2.4188843265857e-17),axial_angular_frequency_rad_s=np.sqrt(kappa/m)/2.4188843265857e-17,quadrupole_x=monodromy(a,q),quadrupole_z=monodromy(a,-q),quasistatic_parameter_at_2_bohr=Omega*2/137.035999084,rf_field_at_2_bohr_V_m=2*A*5.14220674763e11);print('trap',trap,flush=True)
 eligible=[x for x in runs if x['ground_probability']>=.9999];best=min(eligible,key=lambda x:x['T_fs']) if eligible else None
 (D/'energy_actuator_results.json').write_text(json.dumps(dict(runs=runs,fastest_sampled_at_99_99_percent=best,trap=trap),indent=2))
if __name__=='__main__':main()
