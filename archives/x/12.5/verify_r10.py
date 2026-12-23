"""R10 exact rational certificates for the prescribed magnetic shell and local trap;
separately labelled floating cross-checks, no external specialist solver."""
from fractions import Fraction as F
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import expm
p=Path(__file__).resolve().parent; d=json.loads((p/'r10_design.json').read_text()); R=lambda k:F(d[k])
# Exact rational enclosures using alternating Machin series and positive log series.
def atan_interval(x,n):
    z=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0)); zz=z+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(z,zz),max(z,zz)
u,v=atan_interval(F(1,5),32); w,z=atan_interval(F(1,239),12); pl,pu=16*u-4*z,16*v-4*w
assert pu-pl<F('1e-43')
lnl=2*sum((F(1,3)**(2*k+1)/F(2*k+1) for k in range(35)),F(0)); lnu=lnl+2*F(1,3)**71/(71*(1-F(1,9)))
mu0l,mu0u=4*pl*F('1e-7'),4*pu*F('1e-7'); h=F('6.62607015e-34'); hl,hu=h/(2*pu),h/(2*pl); kb=F('1.380649e-23')
m,D,rho,chi,mu,g=map(R,['mass_kg','separation_m','density_kg_m3','chi_v','spin_moment_J_T','g_m_s2']); L=d['echo_periods']; assert L%2==0
V=m/rho; t1=1/(1+chi/3); tmax=1/(1+chi)
Cl,Cu=-chi*V*t1/mu0u,-chi*V*t1/mu0l
# Spin test moment sees transmitted field; exact self-consistency in affine model.
Gl,Gu=4*L*mu*mu0l/(-chi*V*D),4*L*mu*mu0u/(-chi*V*D)
B=-m*g*D/(4*L*mu*t1); assert B<0
ol2,ou2=Gl**2*Cl/m,Gu**2*Cu/m
ol,ou=F('4196'),F('4197'); assert ol**2<ol2<ou2<ou**2
Tl,Tu=2*pl*L/ou,2*pu*L/ol; assert F('.00598')<Tl<Tu<F('.00600')
fl,fu=mu*t1*Gl,mu*t1*Gu
# Low multipoles exact: inverse of masked Gram blocks via Fraction elimination.
a,b,c,rstar,req=map(R,['magnet_inner_radius_m','magnet_outer_radius_m','aperture_cosine','field_certificate_radius_m','equilibrium_ball_radius_m']); N=d['cancel_multipoles_through']; assert b==4*a and N==8
ps=[[F(1)],[F(0),F(1)]]
for l in range(1,20):
    q=[F(0)]*(l+2)
    for j,x in enumerate(ps[l]): q[j+1]+=F(2*l+1,l+1)*x
    for j,x in enumerate(ps[l-1]): q[j]-=F(l,l+1)*x
    ps.append(q)
def integ(l,k): return sum((F(2)*x*y*c**(i+j+1)/(i+j+1) for i,x in enumerate(ps[l]) for j,y in enumerate(ps[k]) if (i+j)%2==0),F(0))
A=[[F(2*l+1,2)*integ(l,k) for k in range(1,N+1)] for l in range(1,N+1)]
def solve(A,b):
    Q=[row.copy()+[v] for row,v in zip(A,b)]; n=len(Q)
    for i in range(n):
        k=next(k for k in range(i,n) if Q[k][i]); Q[i],Q[k]=Q[k],Q[i]; v=Q[i][i]; Q[i]=[x/v for x in Q[i]]
        for j in range(n):
            if j!=i:
                v=Q[j][i]; Q[j]=[x-v*y for x,y in zip(Q[j],Q[i])]
    x=[q[-1] for q in Q]; assert all(sum(u*v for u,v in zip(row,x))==b for row,b in zip(A,b)); return x
u1=solve(A,[F(j==0) for j in range(N)]); u2=solve(A,[F(j==1) for j in range(N)])
# a1=B/(mu0*(2/3)*ln2), a2=G/(mu0*(6/5)*(1/a-1/b)). Use absolute upper coefficients.
a1U=abs(B)/(mu0l*F(2,3)*2*lnl); a2U=Gu/(mu0l*F(6,5)*(1/a-1/b))
Mupper=sum(abs(x)*a1U+abs(y)*a2U for x,y in zip(u1,u2))
# Signed coefficient intervals; odd bias negative, even gradient positive.
a1L=abs(B)/(mu0u*F(2,3)*2*lnu); a2L=Gl/(mu0u*F(6,5)*(1/a-1/b))
Mc=[-v*(a1L+a1U)/2+w*(a2L+a2U)/2 for v,w in zip(u1,u2)]
Me=[abs(v)*(a1U-a1L)/2+abs(w)*(a2U-a2L)/2 for v,w in zip(u1,u2)]
# |P'_l|<=l(l+1)/2 (from P'_l=sum (2j+1)P_j over alternate j).
lip=sum((abs(v)+e)*F(l*(l+1),2) for l,(v,e) in enumerate(zip(Mc,Me),1))
def M_at(u): return sum(v*sum(z*u**j for j,z in enumerate(ps[l])) for l,v in enumerate(Mc,1))
Mcert=max(abs(M_at(-c+2*c*i/400)) for i in range(401))+sum(Me)+lip*c/400
assert Mcert<F('1e6')
x=rstar/a; errs=[F(0)]*3
for l in range(N+1,21):
    e1=sum(F(2*l+1,2)*integ(l,k)*v for k,v in enumerate(u1,1)); e2=sum(F(2*l+1,2)*integ(l,k)*v for k,v in enumerate(u2,1))
    al=abs(e1)*a1U+abs(e2)*a2U
    coef=mu0u*F(l+1,2*l+1)*al*(1-F(1,4)**(l-1))/(l-1)
    for k in range(1,4): errs[k-1]+=coef*math.prod(range(l-k+1,l+1))*x**(l-k)/a**(k-1)
for k in range(1,4):
    l=21; major=mu0u*Mupper*F(l+1,l-1)*math.prod(range(l-k+1,l+1))*x**(l-k)/a**(k-1)
    # ratio <= x*(l+2)/(l+1)*(l+1)/(l+1-k); monotonically decreasing for l>=21
    assert x*F(l+2,l+1-k)<F('.09'); errs[k-1]+=major/(1-F('.09'))
E1,E2,E3=errs; Baff=abs(B)+Gu*rstar
# Exact linear sphere response operator on incident gradients; tmax includes all multipoles.
crU=-chi*V/mu0l
forceU=crU*tmax*(Baff*E2+Gu*E1+E1*E2)
hessU=crU*tmax*(2*Gu*E2+E2**2+(Baff+E1)*E3)
kmin=Cl*Gl**2/4
assert hessU<kmin/100 and forceU<(kmin-hessU)*req
# Field certificate includes displaced material sphere.
radU=F('4.09e-7'); assert 4*pl*radU**3*rho/3>m and radU+req<rstar
shiftU=forceU/(kmin-hessU)
# Phase-space closure for relative frequency error: derive sufficient inequality below.
x0sqL=hl/(2*m*ou); e=F('0.00002')
# |alpha| <= pi L D/(2 x0) * |eps|/(1-|eps|)^(3/2); with initial n0, ideal forced oscillator.
closure_logU=(R('initial_occupation')+F(1,2))*(pu*L*D*e/2)**2/(x0sqL*(1-e)**3)
assert closure_logU<R('noise_log_budget_each')
# Model-level finite CORPSE visibility as in R9 (same direct inputs, different frequency and 6 pulses).
Dp=R('white_force_Dp_SI'); n0=R('initial_occupation'); T2=R('spin_T2_s'); Rabi=R('effective_rabi_Hz'); detU=2*pu*R('detuning_Hz')
# A= pi D^2 (4L^2+5)/(12 L Omega), B=pi D^2 Omega (4L^2-1)/(12L)
Au=pu*D**2*(4*L*L+5)/(12*L*ol)
lamU=Dp*Au/hl**2; gasU=R('gas_pressure_Pa')*pu*radU**2*146/(kb*R('gas_temperature_K')); assert 146**2>8*kb*R('gas_temperature_K')/(pl*R('gas_mass_kg'))
badU=(gasU+R('extra_event_rate_s')+1/(2*T2))*Tu
tau=F(13)/(6*Rabi); Vx=hu/(2*m*ol)*(1+2*n0)+2*Dp*Tu/(m*ol)**2; Vp=m*hu*ou*(1+2*n0)/2+2*Dp*Tu
X,Y,Z,P=F('5.002e-10'),F('2.502e-19'),F('1.253e-28'),F('2.1e-21')
assert X**2>(D/2)**2+Vx and Y**2>(D/2)**4+6*(D/2)**2*Vx+3*Vx**2 and Z**2>(D/2)**6+15*(D/2)**4*Vx+45*(D/2)**2*Vx**2+15*Vx**3 and P**2>(m*ou*D/2)**2+Vp
u=fu/hl; wrl=2*pl*Rabi; cs,rt=F('8.2e-11'),F('0.000105'); assert cs**2>2*Dp/(3*m*m) and rt**2>tau
move=u*(ou**2*tau**3*X/6+tau**2*P/(2*m)+fu*tau**3/(3*m)+F(2,5)*cs*tau*tau*rt)
freeze=F('.323')/wrl**2*(u*u*Y+u*detU*X+detU**2/4)+tau**3/6*(u**3*Z+3*u*u*detU/2*Y+3*u*(detU/2)**2*X+(detU/2)**3)
assert F('1.732051')**2>3 and 2*F('1.732051')-pl<F('.323')
eps=(2*L-2)*(freeze+2*move); Vlo=1-lamU-2*eps-2*badU; Fjoint=1-lamU/4-n0-Dp*Tu/(2*m*hl*ol)-eps-badU/2
assert Vlo>F('.99') and Fjoint>F('.995')
# Floating cross-checks and design diagnostics, not interval claims.
pi=math.pi; hb=h/(2*F(str(pi))); mf,Df,Gf,Om,Cf,bias,t=map(float,(m,D,Gu,math.sqrt(float(ol2)),Cl,B,t1)); Tf=2*pi*L/Om; ff=float(mu)*t*Gf; x0=math.sqrt(float(hu)/(2*mf*Om));
co1=float(B)/(4*pi*1e-7*2/3*math.log(4)); co2=Gf/(4*pi*1e-7*6/5*float(1/a-1/b)); Ms=np.array([float(i)*co1+float(j)*co2 for i,j in zip(u1,u2)])
# Exact arcs and correlation filter for uniform bias noise.
y=[]; qs=[0]
for j in range(2*L):
    y.append((-1)**j*(1 if j<L else -1)); qs.append(2*y[-1]-qs[-1])
assert qs[-1]==0 and sum(y)==0 and max(map(abs,qs))==2*L
ell=pi/Om; dpath=lambda j,s:Df/(2*L)*(y[j]+(qs[j]-y[j])*np.cos(Om*s)); dacc=lambda j,s:-Df/(2*L)*(qs[j]-y[j])*Om**2*np.cos(Om*s)
acc2=sum(quad(lambda s:dacc(j,s)**2,0,ell,epsabs=1e-28)[0] for j in range(2*L))
acc2a=pi*Df**2*Om**3*(4*L*L-1)/(12*L); assert abs(acc2/acc2a-1)<1e-12
k2int=(mf/Gf)**2*acc2; sbmax=2*float(hu)**2*float(R('noise_log_budget_each'))/k2int
geom=(float(c)+float(c)**3)/(12*pi)*(float(a)**-3-float(b)**-3)
loss_s=sbmax/(2*4*pi*1e-7*float(kb)*float(R('magnet_temperature_K'))*geom)
# exact detuned oscillator response and independent complex integral.
for de in [-.002,-.00002,.00002,.002]:
    W=Om*(1+de); r=np.exp(1j*W*ell); integ0=(r-1)/(1j*W)*sum(y[j]*r**j for j in range(2*L)); exact=4/W*abs(1/np.tan(pi*de/2))*np.sin(L*pi*de/2)**2
    assert abs(abs(integ0)-exact)<1e-14
# spin-1 quadrupole matrices, exact circular drive algebra and 3x3 numeric propagation.
Sp=np.array([[0,np.sqrt(2),0],[0,0,np.sqrt(2)],[0,0,0]],complex); Sm=Sp.T; Sx=(Sp+Sm)/2; Sy=(Sp-Sm)/(2j); Sz=np.diag([1,0,-1]); Qx=Sx@Sx-Sy@Sy; Qy=Sx@Sy+Sy@Sx; P0=np.diag([0,1,0]); assert np.linalg.norm(P0@Qx)<1e-14 and np.linalg.norm(P0@Qy)<1e-14 and abs((Sz@Qx-Qx@Sz-2j*Qy)).max()<1e-14
# In cycles/sec: internal double-quantum drive coefficient dE, Rabi=2dE.
Ei=float(Rabi/(2*R('transverse_stark_Hz_per_V_m'))); Ee=Ei*float((R('diamond_relative_permittivity')+2)/3); wz=float(mu)*t*bias/float(hu); wq=2*abs(wz); wr=2*pi*float(Rabi); Dnv=2*pi*float(R('zero_field_splitting_Hz')); Hrot=Dnv*Sz@Sz+wr/2*Qx
U=expm(-1j*Hrot*(pi/wr)); assert abs(abs(U[0,2])-1)<1e-13 and abs(U[1,2])<1e-13
# Aperture radiative collection and single Gaussian beam plane benchmark.
lam=float(R('wavelength_m')); zplane=float(a*c); rplane=float(a)*math.sqrt(1-float(c)**2); wmin=math.sqrt(2*lam*zplane/pi); passfrac=1-math.exp(-2*rplane**2/wmin**2)
# uniform electric rotating field, dielectric loss energy per loss factor in ideal sphere.
Eloss_per_epsim=wq*8.8541878128e-12*Ei**2*float(V)*(2*L-2)*float(tau)
# Generic isotropic photon absorption/emission Rayleigh-envelope coefficient; D^2 T conservative.
Rbody=(3*float(V)/(4*pi))**(1/3); c0=299792458; zeta6=pi**6/945
ph_coeff=(80*zeta6/pi)*Rbody**3/c0**5*(float(kb)/float(hu))**6*Df**2*Tf
out={'scope':d['scope'],'rational_enclosures':{'omega_z_rad_s':[float(ol),float(ou)],'time_s':[float(Tl),float(Tu)],'gradient_T_m':[float(Gl),float(Gu)],'bias_T':float(B),'shell_M_upper_A_m':float(Mcert),'shell_M_coefficient_sum_upper_A_m':float(Mupper),'field_derivative_upper':[float(e) for e in errs],'force_residual_upper_N':float(forceU),'hessian_error_upper_N_m':float(hessU),'minimum_affine_stiffness_lower_N_m':float(kmin),'equilibrium_shift_upper_m':float(shiftU),'relative_stiffness_error_upper':float(hessU/kmin),'closure_log_upper_at_20ppm':float(closure_logU),'ideal_effective_pulse_trace_error_upper':float(eps),'ideal_effective_visibility_lower':float(Vlo),'ideal_effective_peak_fidelity_lower':float(Fjoint)},'floating_diagnostics':{'frequency_z_Hz':Om/(2*pi),'frequency_xy_Hz':Om/(4*pi),'time_s':Tf,'force_N':ff,'x_zpf_m':x0,'M_coefficients_A_m':Ms.tolist(),'uniform_B_two_sided_white_PSD_max_T2_s':sbmax,'uniform_B_sqrt_two_sided_PSD_T_sqrt_s':math.sqrt(sbmax),'local_isotropic_Debye_loss_s_max':loss_s,'electric_internal_V_m':Ei,'electric_external_V_m':Ee,'electric_drive_Hz':wq/(2*pi),'electric_heat_per_eps_im_J':Eloss_per_epsim,'isotropic_free_space_collection':1-float(c),'dipole_free_space_collection_upper':1.5*(1-float(c)),'Gaussian_plane_capture':passfrac,'Gaussian_min_beam_radius_m':wmin,'thermal_photon_log_coefficient_per_K6_and_loss_envelope':ph_coeff,'T_K_at_1e_3_log_eta_1':(float(R('noise_log_budget_each'))/ph_coeff)**(1/6)},'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__}}
(p/'r10_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2));print('PASS: exact Fraction assertions and labelled floating checks')
