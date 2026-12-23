#!/usr/bin/env python3
"""V3 independent numerical diagnostics. Analytic proofs in manuscript.
Not interval arithmetic, not a Maxwell/FEL external solver, not experimental data.
"""
import json, platform, math
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.interpolate import PchipInterpolator
import mpmath as mp
from scipy.constants import c,hbar,m_e,e,epsilon_0
mp.mp.dps=65
M=mp.mpf('510998.95'); hc=mp.mpf('197.3269804') # eV nm
P=lambda K: mp.sqrt(K*(2*M+K)) # pc in eV
K=lambda p: p*p/(mp.sqrt(M*M+p*p)+M)

def collection(g,ge,ki,ke,phi,det=0):
    k=ki+ke; G=(ge+k)/2+phi
    A=2*g*g*G/(G*G+det*det)
    return ke*A/(ge*k+A*(ge+k))

def optimum(g,ge,ki,phi):
    x=math.sqrt(ki*ki+ki*(ge+2*phi+4*g*g/ge)+4*g*g)
    # D(ki)/ge = ki^2+(ge+2phi+4g^2/ge)ki+4g^2, BUT constant D=4g^2*ge / ge
    return x,collection(g,ge,ki,x,phi)

# Exact integrated master equation checked independently via linear solve.
rng=np.random.default_rng(313); errs=[]; opts=[]
for i in range(80):
    g,ge,ki,ke,phi,det=10**rng.uniform(-1.3,.8,6)
    k=ki+ke; G=(ge+k)/2+phi
    # y = Im rho_ec; populations and real/imaginary coherences
    L=np.array([[-ge,0,0,-2*g],[0,-k,0,2*g],[0,0,-G,det],[g,-g,-det,-G]])
    integrated=np.linalg.solve(-L,[1,0,0,0]); got=ke*integrated[1]
    errs.append(abs(got-collection(g,ge,ki,ke,phi,det)))
    x,eta=optimum(g,ge,ki,phi)
    o=minimize_scalar(lambda lx:-collection(g,ge,ki,math.exp(lx),phi),bounds=(math.log(x)-8,math.log(x)+8),method='bounded',options={'xatol':1e-12})
    opts.append(abs(eta+o.fun))
assert max(errs)<1e-12 and max(opts)<1e-12
loss=[]
for phi in [0,.01,.1,1]:
    g=1; ge=.01; ki=.01
    x,eta=optimum(g,ge,ki,phi); coh=collection(g,ge+2*phi,ki,x,0)
    loss.append(dict(phi_over_g=phi,kappa_e_over_g=x,eta_population=eta,eta_coherent=coh,avg_qubit_fidelity_upper=(3+eta+2*math.sqrt(coh))/6))

# Exact kinematic phase matching and ideal linear grating mode spectrum.
gratings=[]; sheets=[]
for k0 in [10,100,1000,200000]:
    eps=mp.mpf(1); k0=mp.mpf(k0); n=mp.mpf('1.2' if k0==200000 else '1.5'); p0=P(k0); p1=P(k0-eps); Q=p0-p1
    delta=K(p1-Q)-K(p1)+eps
    q=Q/hc; G=(Q-n*eps)/hc
    assert G>0 and q>eps/hc
    def det(j,d):
        p=[p0,p1][j]; return K(p-Q-n*d)-K(p)+eps+d
    # Unique local root of the second detuning. Monotonic if v_e<c/n over band.
    root=mp.findroot(lambda d:det(1,d),(-delta*2,-delta/2)); spacing=-2*root
    assert spacing>0 and eps-3*spacing>0
    vals=[(j,l,abs(det(j,l*spacing))) for j in [0,1] for l in range(-3,4) if (j,l)!=(0,0)]
    dmin=min(v[2] for v in vals)
    L=mp.pi*hc/(n*spacing) # nm
    beta=p0/(M+k0); gE=mp.pi*hc*beta/(2*L)
    chi=mp.sqrt(q*q-(eps/hc)**2) # nm^-1
    T=float(L)*1e-9/(float(beta)*c)
    w=math.sqrt(hbar*T/(2*m_e*float(1+k0/M)))*1e9
    gratings.append(dict(K_eV=float(k0),mode_index=float(n),period_nm=float(2*mp.pi/G),cavity_length_um=float(L/1000),FSR_eV=float(spacing),recoil_eV=float(delta),min_detuning_eV=float(dmin),g_over_min=float(gE/dmin),drift_rms_nm=w,evanescent_decay_nm=float(1/chi),drift_over_decay=w*float(chi),checked_detunings=13))
    # Exact vacuum Maxwell + causal, local Drude surface current. Illustrative free-mass 2DEG.
    om=float(eps)*e/hbar; qsi=float(q)*1e9; chisi=float(chi)*1e9
    D=2*epsilon_0*om**2/chisi
    ns=D*m_e/e**2; kf=math.sqrt(2*math.pi*ns); vf=hbar*kf/m_e
    phvel=om/qsi; upper=(vf*qsi+hbar*qsi*qsi/(2*m_e))/om
    # One-quantum positive-frequency field at distance 1/chi. Normalize to U=hw/4.
    # g_E target = 0.002 * recoil, exact collinear spinor velocity.
    v01=c*math.sin((math.atan(float(p0/M))+math.atan(float(p1/M)))/2)
    g_target=.002*float(delta)*e
    hz2_area=hbar*om*epsilon_0*om**2*chisi/(2*(qsi*qsi+chisi*chisi))
    ez2_area=chisi**2*hz2_area/(om*epsilon_0)**2*math.exp(-2)
    area=(e*v01/om)**2*ez2_area/g_target**2
    coeff=2*chisi**2/(qsi*qsi+chisi**2)
    # require kappa_i/g <=.01, in weak damping expansion
    nu_max=.01*(g_target/hbar)/coeff
    sheets.append(dict(K_eV=float(k0),drude_weight_S_per_s=D,ns_m2=ns,q_over_kF=qsi/kf,vF_over_phase=vf/phvel,particle_hole_upper_over_omega=upper,area_um2=area*1e12,weak_loss_nu_max_s=nu_max,weak_loss_tau_min_s=1/nu_max,mode_energy_rate_over_nu=coeff))

# Self-consistent, lossless single-wave Hamiltonian exact synchronous solution.
# Dimensionless hbar=m=c=1, no claim about physical machine.
N=10; G=.002; om=.01; E0=2.; a0=10.; T=800.
fel=[]
for theta in [math.pi/2,math.pi/3]:
    sn=math.sin(theta); cs=math.cos(theta)
    def aa(t):return a0+G*N*sn*t
    def ee(t):
        a=aa(t); return E0-om*(a*a-a0*a0)/N+2*G*cs*(a-a0)
    def vv(t):return math.sqrt(1-1/ee(t)**2)
    def qq(t):return (om-G*N*cs/aa(t))/vv(t)
    # Build a STATIC spatial taper by integrating the reference position.
    ts=np.linspace(-1,T+1,20001)
    zs=solve_ivp(lambda t,y:[vv(t)],(ts[0],ts[-1]),[0.],t_eval=ts,rtol=3e-13,atol=3e-13).y[0]
    zs-=np.interp(0,ts,zs)
    # interpolating time from z; phase is theta+phi_ref(t)
    inv=PchipInterpolator(zs,ts,extrapolate=True)
    # phi_ref(t) = om*t - cot(theta)*log(a/a0)
    def psi(z):
        t=float(inv(z));return theta+om*t-(cs/sn)*math.log(aa(t)/a0)
    def rhs(t,y):
        z,p,a,phi=y; th=psi(z)-phi; q=qq(float(inv(z)))
        return [p/math.sqrt(1+p*p),-2*G*q*a*math.sin(th),G*N*math.sin(th),om-G*N*math.cos(th)/a]
    sol=solve_ivp(rhs,(0,T),[0,math.sqrt(E0*E0-1),a0,0],rtol=1e-10,atol=1e-12,t_eval=np.linspace(0,T,1001))
    assert sol.success
    z,p,a,phi=sol.y
    phases=np.array([psi(x) for x in z])-phi
    ham=N*np.sqrt(1+p*p)+om*a*a-2*G*N*a*np.cos(phases)
    max_h=float(np.max(np.abs(ham-ham[0]))); max_e=float(np.max(np.abs(np.sqrt(1+p*p)-np.array([ee(t) for t in sol.t]))))
    assert max_h<1e-6 and max_e<1e-6
    beam=N*(E0-ee(T)); gain=om*(aa(T)**2-a0*a0); switch=2*G*N*cs*(aa(T)-a0)
    assert abs(gain-beam-switch)<1e-12
    fel.append(dict(theta_rad=theta,beam_extraction=beam/(N*(E0-1)),field_gain=gain,switch_work=switch,beam_loss=beam,q_initial=qq(0),q_final=qq(T),hamiltonian_max_residual=max_h,analytic_energy_max_disagreement=max_e,phase_max_error=float(np.max(np.abs(phases-theta)))))

# Loss-flagged two-arm QFI analytic optimum verified numerically.
metro=[]
for amp in [.1,.25,.5,.8,1.]:
    def F(s):return 4*s*(1-s)*amp**2/(1-s+s*amp**2)
    opt=1/(1+amp); maximum=4*amp**2/(1+amp)**2
    num=minimize_scalar(lambda s:-F(s),bounds=(0,1),method='bounded')
    assert abs(F(opt)-maximum)<1e-13 and abs(num.fun+maximum)<1e-10
    metro.append(dict(sample_amplitude=amp,sample_arm_probability=opt,max_QFI=maximum,loss_probability=opt*(1-amp**2)))
report=dict(verification='PASS: floating-point diagnostics only; analytic proofs separate',versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),loss_linear_solve_max_error=max(errs),loss_optimization_max_error=max(opts),loss=loss,gratings=gratings,sheets=sheets,fel=fel,metrology=metro)
print(json.dumps(report,indent=2));open('verification_v3.json','w').write(json.dumps(report,indent=2)+'\n')
