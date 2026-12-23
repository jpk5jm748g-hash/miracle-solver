"""AC-only two-null three-phase proton trap, harmonic vacuum electrostatics.
Each normalized polynomial solves Laplace and has zero gradient at both sites;
Floquet stability concerns the linearized RF equations only.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.constants import hbar, proton_mass as mp, elementary_charge as e, pi
base=Path(__file__).parent
Q1=np.diag([1.,-1.,0.])
Q2=np.array([[0,0,1],[0,0,0],[1,0,0]],float)
Q3=np.array([[0,0,0],[0,0,1],[0,1,0]],float)
Q=[Q1,Q2,Q3];phi=[0,pi/3,2*pi/3]
def run(qref):
    kappa=qref/2
    def D(t):
        H=sum(mat*np.cos(t+angle) for mat,angle in zip(Q,phi))
        J=np.block([[np.zeros((3,3)),np.eye(3)],[-kappa*H,np.zeros((3,3))]])
        return J
    def ode(t,M):return (D(t)@M.reshape(6,6)).ravel()
    sol=solve_ivp(ode,(0,2*pi),np.eye(6).ravel(),rtol=1e-10,atol=1e-12,method='DOP853')
    M=sol.y[:,-1].reshape(6,6)
    eig=np.linalg.eigvals(M)
    stable=bool(np.max(abs(abs(eig)-1))<1e-8)
    frac=sorted([abs(np.angle(z))/(2*pi) for z in eig if np.angle(z)>1e-8])
    return {'qref':qref,'kappa':kappa,'floquet_stable':stable,
            'multipliers':[[v.real,v.imag] for v in eig],
            'fraction_of_drive_Floquet_secular_freq':frac,
            'max_radial_modulus_departure':float(np.max(abs(abs(eig)-1))),
            'monodromy_symplectic_det':float(np.linalg.det(M))}
res=[run(q) for q in [0.12,0.20,0.28,0.35]]
for r in res:print(r['qref'],r['floquet_stable'],r['fraction_of_drive_Floquet_secular_freq'])
fRF=1e9;Omega=2*pi*fRF;r0=1e-7;sig=1e-8
for r in res:
 r['drive_frequency_Hz']=fRF
 r['required_Vrf_volts']=r['qref']*mp*Omega**2*r0**2/(2*e)
 r['min_effective_secular_Hz']=min(r['fraction_of_drive_Floquet_secular_freq'])*fRF if r['floquet_stable'] else None
 r['gaussian_ground_width_m']=np.sqrt(hbar/(2*mp*2*pi*r['min_effective_secular_Hz'])) if r['floquet_stable'] else None
 r['width_to_design_sigma_ratio']=r['gaussian_ground_width_m']/sig if r['floquet_stable'] else None
out={'polynomials':'f1=(x^3-3xy^2-3s^2 x)/(6s), f2=[z(x^2-s^2)-z^3/3]/(2s), f3=xyz/s (dimension length^2)',
'phase_rad':phi,'two_rf_nulls':'(+s,0,0),(-s,0,0)','laplace_exact':'True for each polynomial',
'Floquet_Monodromy_results':res,
'limitations':'Linearized ideal RF: global trap depth, nonlinear escape, surface electrodes, quantum Floquet packets, motional heating and physical Maxwell B not assessed'}
(base/'rf_verification.json').write_text(json.dumps(out,indent=2))
