"""Exact planar TM dispersion with Drude claddings, PEC lateral walls.
Complex roots computed numerically, not interval certified. Longitudinal mirror mismatch not solved.
"""
import json,itertools,numpy as np
from scipy.constants import c,epsilon_0,mu_0
from scipy.integrate import quad
from scipy.optimize import root
from r3 import D
from r5_ports import W,TACT,NR,LZ,mirror
from r4_thermal_design import guide

def solve(f,sigma,tau,w=W,t=TACT,n=NR):
    om=2*np.pi*f;k0=om/c;ed=n*n;em=1+1j*sigma/(epsilon_0*om*(1-1j*om*tau));a=t/2
    # solve dimensionless kappa_d^2*t^2; avoids cancellation in q near the dielectric light line
    def fun(z):
        kd2=complex(*z)/t**2;kd=np.lib.scimath.sqrt(kd2);km=np.lib.scimath.sqrt(kd2+(ed-em)*k0*k0);F=t*(kd*np.tanh(kd*a)/ed+km/em);return [F.real,F.imag]
    approx=-2*ed*t*np.lib.scimath.sqrt((ed-em)*k0*k0)/em;sol=root(fun,[approx.real,approx.imag],tol=1e-11);u=complex(*sol.x);kd=np.lib.scimath.sqrt(u)/t;q=np.lib.scimath.sqrt(ed*k0*k0+kd*kd);km=np.lib.scimath.sqrt(q*q-em*k0*k0);beta=np.lib.scimath.sqrt(q*q-(np.pi/w)**2)
    assert np.linalg.norm(fun(sol.x))<1e-9 and q.imag>0 and km.real>0 and beta.imag>0
    # With H_t(0)=1, H_t(y)=cosh(kd*y) in core and H_t(a)*exp(-km*(y-a)) in metal.
    Hm=np.cosh(kd*a);ic=2*quad(lambda y:abs(np.cosh(kd*y))**2,0,a,epsabs=1e-15)[0];im=abs(Hm)**2/km.real;idc=2*quad(lambda y:abs(kd*np.sinh(kd*y))**2,0,a,epsabs=1e-6)[0];idm=abs(km)**2*im
    # Time averaged energy flux along planar propagation direction and dissipation per length.
    Pc=0.5*np.real(q/(om*epsilon_0*ed))*ic;Pm=0.5*np.real(q/(om*epsilon_0*em))*im;P=Pc+Pm;Am=em.imag*(abs(q)**2*im+idm)/(2*om*epsilon_0*abs(em)**2);err=abs(2*q.imag*P-Am)/Am
    assert err<1e-8 and P>0
    # Poynting flux along z after lateral standing-wave construction; same normalization cancels.
    alpha=2*beta.imag/100;rs=np.sqrt(np.pi*f*mu_0/sigma);b0=np.sqrt((n*k0)**2-(np.pi/w)**2);pert=2*rs*(n*k0)**2/(om*mu_0*b0*t)/100
    # PEC barrier model retained only as separate comparison; exact joint lossy facet not claimed.
    r,tr,_=mirror(f,w,4e-6);am=-np.log(abs(r)**2)/(100*LZ)
    return dict(f_THz=f/1e12,sigma_Sm=sigma,tau_fs=tau*1e15,relative_eps_m=[em.real,em.imag],q_m1=[q.real,q.imag],beta_m1=[beta.real,beta.imag],alpha_exact_top_bottom_cm=alpha,alpha_pert_top_bottom_cm=pert,alpha_R5_all_walls_cm=float(guide(w,t,f)),alpha_PEC_mirror_cm=am,power_balance_rel=err,dispersion_res=float(np.linalg.norm(fun(sol.x))),core_flux_Wm=Pc,metal_flux_Wm=Pm,metal_loss_Wm2=Am,metal_penetration_nm=1e9/km.real)
if __name__=='__main__':
    rows=[solve(f*1e12,s,t*1e-15) for f,s,t in itertools.product([3.2,4.04682,5.0],[1e7,2e7,4.1e7],[10,30,50])]
    (D/'r6_maxwell.json').write_text(json.dumps(rows,indent=2));print('cases',len(rows),'max residual',max(r['power_balance_rel'] for r in rows));print([r for r in rows if r['f_THz']==4.04682])
