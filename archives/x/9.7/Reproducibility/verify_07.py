#!/usr/bin/env python3
"""R47: constructive finite-electrode *logical* transition and short-time entanglement.

An analytic inequality (R47_section.tex) is the theorem. This script independently
checks its constants via high-precision Bessel functions and SciPy, checks circular
and cosine transverse sectors, and evaluates one sample point-packet matrix element.
It does not simulate lossy Maxwell QED, all electron modes, or hardware fidelity.
"""
import json
from pathlib import Path
from math import pi, cos, exp, sqrt
import numpy as np
import mpmath as mp
from scipy.special import iv, kv, k0, jn_zeros, jv
from scipy.constants import e, epsilon_0, hbar
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent
b,s,xi,R,a,L,Z=0.5,1.0,0.01,20.0,1.0,30.0,2.0
r_src=s-xi
r_e=R+a
D=(R-a)-(s+xi)
kappa=pi/(2*Z)
x=kappa*D
ang_c=(s-xi)/(s+xi)
vert_h=cos(kappa*a)*cos(kappa*xi)

# Exact annular Dirichlet resolvent factor, inherited without modification from R46.
def gmn_scipy(m,k, rr, rp, Z=Z):
    kap=k*pi/(2*Z)
    U=iv(m,kap*rp)*kv(m,kap*b)-kv(m,kap*rp)*iv(m,kap*b)
    V=iv(m,kap*L)*kv(m,kap*rr)-kv(m,kap*L)*iv(m,kap*rr)
    DD=iv(m,kap*L)*kv(m,kap*b)-kv(m,kap*L)*iv(m,kap*b)
    return U*V/DD

mp.mp.dps=70
m=lambda x:mp.mpf(str(x))
def gmn_mp(mm,kk,rr,rp,Z=Z):
    kap=mp.pi*kk/(2*m(Z)); rr=m(rr);rp=m(rp)
    UU=mp.besseli(mm,kap*rp)*mp.besselk(mm,kap*m(b))-mp.besselk(mm,kap*rp)*mp.besseli(mm,kap*m(b))
    VV=mp.besseli(mm,kap*m(L))*mp.besselk(mm,kap*rr)-mp.besselk(mm,kap*m(L))*mp.besseli(mm,kap*rr)
    DD=mp.besseli(mm,kap*m(L))*mp.besselk(mm,kap*m(b))-mp.besselk(mm,kap*m(L))*mp.besseli(mm,kap*m(b))
    return UU*VV/DD

g_min=gmn_mp(1,1,R+a,s-xi)
g_min_float=float(g_min)
assert g_min>0
assert abs(g_min_float/gmn_scipy(1,1,R+a,s-xi)-1)<5e-12

# Vertical tail: all k>=2 INCLUDING EVEN k from asymmetric compact packets.
xt=mp.pi*m(D)/(2*m(Z))
tail_exact=sum(mp.besselk(0,k*xt) for k in range(2,12))
tail_upper=mp.sqrt(mp.pi/(4*xt))*mp.exp(-2*xt)/(1-mp.exp(-xt))
assert tail_exact>0 and tail_exact<tail_upper
h_mp=mp.cos(mp.pi*m(a)/(2*m(Z)))*mp.cos(mp.pi*m(xi)/(2*m(Z)))
c_mp=(m(s)-m(xi))/(m(s)+m(xi))
L_exact=(4*m(a)/m(Z))*(c_mp*h_mp*g_min-tail_upper)
assert L_exact>0
lower=float(L_exact)
# inherited R46 all-state static operator norm upper envelope
C_packet=4*a/Z*sqrt(pi/(2*x))*exp(-x)/(1-exp(-x))
assert 0<lower<C_packet

# Independent 2D disk quadrature of the *specified* point sources and their
# m=1 Green Fourier coefficient. Circular Bessel mode probability radial.
alpha=jn_zeros(1,1)[0]
norm=1/(pi*jv(2,alpha)**2)
rg, rw=leggauss(70)
rg=(rg+1)/2;rw=rw/2
ph=np.linspace(0,2*pi,144,endpoint=False)
fullsum=0.0
first_only=0.0
normal=0.0
for r,weight in zip(rg,rw):
    prob=norm*jv(1,alpha*r)**2
    for phi in ph:
        er=R+r*np.cos(phi); ez=r*np.sin(phi)
        vs=0.
        for ki in [1,3,5]:
            kk=ki*pi/(2*Z)
            # Midplane source: sin(kappa(z+Z))sin(kappa Z)=cos(kappa z)
            vs+=float(gmn_scipy(1,ki,er,s)*np.cos(kk*ez))
        basic=float(gmn_scipy(1,1,er,s)*np.cos(kappa*ez))
        dw=weight*r*(2*pi/len(ph))*prob
        fullsum+=dw*vs
        first_only+=dw*basic
        normal+=dw
point_matrix=4*a/Z*fullsum
point_first=4*a/Z*first_only
assert abs(normal-1)<4e-13,(normal)
assert point_matrix>point_first*.999 and point_first>lower*1.1
assert point_matrix<C_packet

# Under Rpi-symmetric source, the original real Bessel cosine profile
# q_c(theta,w)=q_+(w)*(1+cos(2arg(w)+theta)). Its extra term does not
# enter the m=1 Coulomb matrix element. Test using full odd-m truncated Green.
Theta=np.linspace(0,2*pi,256,endpoint=False)
for phi in [.04,.42,1.73,3.11]:
    for re,z in [(19.4,0.2),(20.3,-0.9),(21,0)]:
        potential=np.zeros_like(Theta)
        for mm in [1,3,5]:
            for kk in [1,3]:
                val=2/(pi*Z)*float(gmn_scipy(mm,kk,re,s)) * np.cos(kk*pi*z/(2*Z))
                potential+=val*np.cos(mm*Theta)
        circ=np.mean(np.exp(-1j*Theta)*potential)
        cosprof=np.mean(np.exp(-1j*Theta)*potential*(1+np.cos(2*phi+Theta)))
        sineprof=np.mean(np.exp(-1j*Theta)*potential*(1-np.cos(2*phi+Theta)))
        assert abs(cosprof-circ)<1e-18 and abs(sineprof-circ)<1e-18

# Physical constants and R41's full-Hilbert Cauchy--Binet entanglement witness.
Ec=e**2/(4*pi*epsilon_0*1e-6)
nu_min=Ec*lower
omega_min=nu_min/hbar
purity_t2_min=0.5*omega_min**2
assert omega_min>20000
# Evaluate margins for the positivity window (same source geometry, Z variable)
rows=[]
for Z_i in [1.1,1.3,1.5,1.75,2,2.5,3,4,6,8,10]:
    k_i=pi/(2*Z_i); x_i=k_i*D
    gi=float(gmn_mp(1,1,R+a,s-xi,Z_i))
    hi=cos(pi*a/(2*Z_i))*cos(pi*xi/(2*Z_i))
    ti=sqrt(pi/(4*x_i))*exp(-2*x_i)/(1-exp(-x_i))
    Lo=4*a/Z_i*(ang_c*hi*gi-ti)
    Up=4*a/Z_i*sqrt(pi/(2*x_i))*exp(-x_i)/(1-exp(-x_i))
    assert Up>Lo
    rows.append({'Z_over_a':Z_i,'logical_lower_formula':Lo,
                 'all_mode_upper_envelope':Up,'positivity_certificate':Lo>0})

result={
 'scope':'Finite-annulus ideal Dirichlet static electrostatics, R39 physical half-density electronic mode and R44 existing degenerate Bessel doublet',
 'hypotheses':'b/a=0.5,L/a=30,R/a=20,s/a=1,xi/a=0.01,Z/a=2; two arbitrary unit-positive proton densities supported inside balls B_xi(+-s e_x); electron uses circular odd Bessel disk mode; for real cosine profile packets are exact R_pi images',
 'analytic_bound_in_source':'(4a/Z)[((s-xi)/(s+xi))cos(pi a/2Z)cos(pi xi/2Z)g_11(R+a,s-xi) - sqrt(pi/4x)exp(-2x)/(1-exp(-x))], x=pi((R-a)-(s+xi))/(2Z)',
 'g11_min_70digit':mp.nstr(g_min,58),
 'tail_exact_k2_to11_70digit':mp.nstr(tail_exact,58),
 'tail_rigorous_elementary_formula_70digit':mp.nstr(tail_upper,58),
 'lower_dimensionless_70digit':mp.nstr(L_exact,58),
 'lower_dimensionless_float':lower,
 'prior_R46_full_norm_upper_dimensionless':C_packet,
 'min_logical_matrix_element_J':nu_min,
 'min_logical_matrix_element_eV':nu_min/e,
 'min_logical_angular_rate_s_inv':omega_min,
 'purity_defect_t_squared_lower_s_inv2':purity_t2_min,
 'point_charge_sample_numerical_circular_logical_element_dimensionless':point_matrix,
 'point_charge_sample_first_vertical_mode_dimensionless':point_first,
 'sample_transverse_disk_density_quadrature_normalization':normal,
 'symmetric_original_real_cosine_matrix_element_equals_circular_exactly':True,
 'general_source_even_vertical_modes_included':True,
 'all_radial_and_angular_electron_modes_truncated_for_theorem':False,
 'all_mode_leakage_controlled_during_gate':False,
 'full_physical_hardware_certified':False,
 'Z_scan':rows,
 'num_mathematical_new_results':3,
 'note':'Exact analytical bound and strict positivity proof depend on modified-Bessel kernel inequality; numerics independently evaluate fixed parameters. Full time evolution entanglement uses the same first-derivative determinant argument already established in R41 but now has a new device-specific positive input.'
}
(P/'verification_09.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
print('R47 TEST PASS')
for k in ['g11_min_70digit','tail_rigorous_elementary_formula_70digit','lower_dimensionless_70digit','point_charge_sample_numerical_circular_logical_element_dimensionless','min_logical_angular_rate_s_inv','purity_defect_t_squared_lower_s_inv2']:
 print(k,result[k])
