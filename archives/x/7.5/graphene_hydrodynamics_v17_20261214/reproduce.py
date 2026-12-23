#!/usr/bin/env python3
"""Reproduce model-only results in the accompanying manuscript.
SI units throughout; figures are generated from analytic Stokes--Drude solutions.
Requires numpy, scipy, matplotlib. No experimental data are represented.
"""
import math
import json
from pathlib import Path
import numpy as np
from scipy.constants import hbar, e, k as kb
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit
from scipy.special import iv, kv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
V_F=1e6
n=1e16
nu=0.025
tau_mr=40e-12
T=100.0
a,b=1e-6,3e-6
I=1e-6
g=4
kT=kb*T
EF0=hbar*V_F*math.sqrt(math.pi*n)
pref_n=g*kT**2/(2*math.pi*(hbar*V_F)**2)
def moment(j, z):
    return quad(lambda x:x**j*expit(z-x),0,max(80,z+60),epsabs=0,epsrel=1e-12)[0]
z=brentq(lambda zz:pref_n*moment(1,zz)-n,-20,80,xtol=1e-12)
mu=z*kT
epsilon=pref_n*kT*moment(2,z)
w=1.5*epsilon
rho=w/V_F**2
m=rho/n
eta=rho*nu
q=-e
D=lambda aa,bb: aa**-2 - bb**-2

def resistance(aa,bb):
    roh=rho/(2*math.pi*(n*e)**2*tau_mr)*math.log(bb/aa)
    rv=eta/(math.pi*(n*e)**2)*D(aa,bb)
    return roh,rv,roh+rv

def radial_v(r): return I/(2*math.pi*q*n*r)
def pressure_drop_bulk(aa,bb):
    return rho/tau_mr*I/(2*math.pi*q*n)*math.log(bb/aa)
def dissipation_density(r):
    # Dissipation W/m^2 = 2 eta D:D = 4 eta C^2/r^4
    C=I/(2*math.pi*q*n)
    return 4*eta*C**2/r**4

def vals(aa,bb):
    return resistance(aa,bb)

def D_interval(aa,bb,da,db):
    low=(aa+da)**-2-(bb-db)**-2
    high=(aa-da)**-2-(bb+db)**-2
    assert 0<low<high
    return low,high

R1=resistance(a,b)
R2=resistance(2*a,2*b)
DeltaR=R1[2]-R2[2]
DeltaD=D(a,b)-D(2*a,2*b)
eta_hat=math.pi*(n*e)**2*DeltaR/DeltaD
assert abs(eta_hat/eta-1)<1e-12
uncR=0.005
unc_n=0.01*n
unc_r=5e-9
K1L,K1U=D_interval(a,b,unc_r,unc_r)
K2L,K2U=D_interval(2*a,2*b,unc_r,unc_r)
Klo=K1L-K2U; Khi=K1U-K2L
assert Klo>0 and DeltaR>2*uncR
eta_lo=math.pi*((n-unc_n)*e)**2*(DeltaR-2*uncR)/Khi
eta_hi=math.pi*((n+unc_n)*e)**2*(DeltaR+2*uncR)/Klo

# Direct quadrature independent of the closed-form result
Pvis_quad=quad(lambda r:2*math.pi*r*dissipation_density(r),a,b,epsabs=1e-19)[0]
assert abs(Pvis_quad/(I*I)-R1[1])<1e-10
Pmr_quad=quad(lambda r:2*math.pi*r*(rho/tau_mr)*radial_v(r)**2,a,b,epsabs=1e-19)[0]
assert abs(Pmr_quad/(I*I)-R1[0])<1e-10
# Boundary traction ledger:
C=I/(2*math.pi*q*n)
Pstress=4*math.pi*eta*C*C*D(a,b)
assert abs(Pstress-Pvis_quad)<1e-23

rng=np.random.default_rng(20261120)
for _ in range(300):
    aa=10**rng.uniform(-8,-4); bb=aa*rng.uniform(1.05,12)
    η=10**rng.uniform(-20,-16); α=10**rng.uniform(-8,-4)
    Ctest=10**rng.uniform(-9,-5)
    pvis=quad(lambda r: 2*math.pi*r*4*η*Ctest*Ctest/r**4,aa,bb,epsabs=0,epsrel=1e-11)[0]
    pref=4*math.pi*η*Ctest*Ctest*(aa**-2-bb**-2)
    assert abs(pvis/pref-1)<1e-9

# Azimuthal boundary-driven screened swirl, 1 um to 3 um, nonzero gamma.
ld=math.sqrt(nu*tau_mr)
def swirl(r,inner_speed=1.0):
    M=np.array([[iv(1,a/ld),kv(1,a/ld)], [iv(1,b/ld),kv(1,b/ld)]])
    sol=np.linalg.solve(M,[inner_speed,0.0])
    return sol[0]*iv(1,np.asarray(r)/ld)+sol[1]*kv(1,np.asarray(r)/ld)
rs=np.linspace(a,b,301)
assert abs(swirl(a)-1)<1e-11 and abs(swirl(b))<1e-11
assert np.all(swirl(rs[1:-1])>0)

plt.rcParams.update({'font.size':10,'savefig.dpi':170})
fig,axes=plt.subplots(2,2,figsize=(10,8),constrained_layout=True)
axes[0,0].plot(rs*1e6,radial_v(rs),lw=2)
axes[0,0].set(xlabel='Radius r (micrometers)',ylabel='Signed radial drift u_r (m/s)',title='Signed electron drift, I = 1 microampere')
axes[0,0].grid(alpha=.25)
Pcum=I*I*(eta/(math.pi*(n*e)**2))*(a**-2-rs**-2)
Poh=I*I*rho/(2*math.pi*(n*e)**2*tau_mr)*np.log(rs/a)
axes[0,1].plot(rs*1e6,Pcum*1e12,label='Viscous dissipation')
axes[0,1].plot(rs*1e6,Poh*1e12,label='Momentum relaxation')
axes[0,1].set(xlabel='Radius r (micrometers)',ylabel='Cumulative power (picowatts)',title='Energy ledger within the annulus')
axes[0,1].legend();axes[0,1].grid(alpha=.25)
axes[1,0].plot(rs*1e6,swirl(rs))
axes[1,0].set(xlabel='Radius r (micrometers)',ylabel='Azimuthal speed / inner speed',title='Exact boundary-driven vortex mode')
axes[1,0].grid(alpha=.25)
ss=np.linspace(1.1,4,120)
Rvis=np.array([resistance(s*a,s*b)[1] for s in ss])
axes[1,1].plot(ss,Rvis,label='Viscous')
axes[1,1].plot(ss,[R1[0]]*len(ss),label='Ohmic (same aspect ratio)')
axes[1,1].set(xlabel='Geometrical scale factor s',ylabel='Resistance (ohm)',title='Two-scale viscosity identification')
axes[1,1].legend();axes[1,1].grid(alpha=.25)
fig.savefig(ROOT/'figure_transport.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figure_transport.png',bbox_inches='tight')
plt.close(fig)

results={
 'parameters':{'n_m-2':n,'vF_m_s':V_F,'T_K':T,'nu_m2_s':nu,'tau_mr_s':tau_mr,'a_m':a,'b_m':b,'I_A':I},
 'derived':{'kF_m-1':math.sqrt(math.pi*n),'EF0_eV':EF0/e,'mu_T_eV':mu/e,'enthalpy_J_m2':w,'m_effective_kg':m,'rho_kg_m2':rho,'eta_kg_s':eta,'tau_2_s':4*nu/V_F**2,'ell_2_m':4*nu/V_F,'gurzhi_length_m':ld,'Re_inner':abs(radial_v(a))*a/nu},
 'resistance_ohm':{'sample1_ohmic':R1[0],'sample1_viscous':R1[1],'sample1_total':R1[2],'sample2_ohmic':R2[0],'sample2_viscous':R2[1],'sample2_total':R2[2],'difference':DeltaR},
 'inverse':{'eta_point_kg_s':eta_hat,'eta_lower_kg_s':eta_lo,'eta_upper_kg_s':eta_hi,'assumed_R_error_ohm_each':uncR,'assumed_density_error_fraction':0.01,'assumed_radii_error_m_each':unc_r},
 'ledger':{'Pvis_W':Pvis_quad,'Pmr_W':Pmr_quad,'Ptotal_W':(R1[2]*I*I),'Visc_from_traction_W':Pstress},
 'checks':{'randomized_viscous_ledger_tests':300,'swirl_boundary_residual_max':max(abs(swirl(a)-1),abs(swirl(b))),'energy_ledger_error_W':abs(Pvis_quad+Pmr_quad-R1[2]*I*I)}
}
(ROOT/'numeric_results.json').write_text(json.dumps(results,indent=2),encoding='utf8')
for name,val in [('EF eV',results['derived']['EF0_eV']),('eta kg/s',eta),('R Ohm',R1),('R 2',R2),('eta bound', (eta_lo,eta_hi)),('Re',results['derived']['Re_inner'])]: print(name,val)
print('PASS: analytic ledger, inversion, boundary mode, 300 randomized quadratures')
