"""R9: exact rational bounds plus independent local floating-point cross-checks.
No external specialist solver, experimental measurements, or formal proof checker.
"""
import json, math, platform
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import dawsn, eval_legendre
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
d=json.loads((p/'r9_design.json').read_text()); R=lambda k:F(d[k])
def atanb(x,n):
    a=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0)); b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(a,b),max(a,b)
a,b=atanb(F(1,5),32); c,e=atanb(F(1,239),12); pl,pu=16*a-4*e,16*b-4*c
assert pu-pl<F('1e-43')
h=F('6.62607015e-34'); kb=F('1.380649e-23'); hl,hu=h/(2*pu),h/(2*pl)
m,D,fr=map(R,['mass_kg','separation_m','frequency_Hz']); L=d['echo_periods']; assert L%2==0
T=F(L)/fr; ol,ou=2*pl*fr,2*pu*fr; fl,fu=m*ol**2*D/(4*L),m*ou**2*D/(4*L)
A=D**2*(4*L*L+5)/(24*L*fr); Bupper=pu**2*D**2*fr*(4*L*L-1)/(6*L)
# Exact rational signs/endpoints and peak; each segment is a monotone cosine arc.
q=0; ys=[]; qs=[q]
for j in range(1,2*L+1):
    y=(-1)**(j-1)*(1 if j<=L else -1); ys.append(y); q=2*y-q; qs.append(q)
assert q==0 and max(map(abs,qs))==2*L and sum(ys)==0 and sum(ys[:L])==0
assert sum((qs[j]-ys[j])**2 for j in range(2*L))==2*L*(4*L*L-1)//3
ratio=(2*L*L+1)/F(3*L)
rho=R('nominal_density_kg_m3'); chi=R('nominal_abs_susceptibility'); mu=R('spin_moment_J_T'); gL,gU=fl/mu,fu/mu
# mu0 is nominal 4*pi*1e-7, not exact post-2019 SI.
mu0l,mu0u=4*pl*F('1e-7'),4*pu*F('1e-7')
rad=F('4.09e-7'); assert 4*pl*rad**3*rho/3>m
stiffU=chi*m/rho/mu0l*gU*gU/(m*ol*ol); assert stiffU<F('.561')
# Poisson rate, measured pressure not inferred. Maxwellian flux mean speed bound.
mg,Tg,Pg=map(R,['gas_mass_kg','gas_temperature_K','gas_pressure_Pa']); vU=F(146)
assert vU*vU>8*kb*Tg/(pl*mg)
rateU=Pg*pu*rad**2*vU/(kb*Tg); assert rateU<F('.14')
Dp=R('residual_momentum_diffusion_kg2_m2_s3'); n0=R('initial_occupation'); T2=R('spin_T2_s'); opt=R('extra_photon_event_rate_s'); dr=2*pu*R('residual_static_detuning_Hz')
lamU=Dp*A/hl**2; badU=(rateU+opt+1/(2*T2))*T
# Finite composite-pulse comparison: bounds on ideal input moments, all Gaussian histories.
tau=F(13)/(6*R('effective_rabi_Hz')); x0sqU=hu/(2*m*ol)
Vx=x0sqU*(1+2*n0)+2*Dp*T/(m*ol)**2
Vp=m*hu*ou*(1+2*n0)/2+2*Dp*T
X,Y,P=F('5.001e-10'),F('2.501e-19'),F('3.142e-21')
assert X*X>(D/2)**2+Vx and Y*Y>(D/2)**4+6*(D/2)**2*Vx+3*Vx**2
assert P*P>(m*ou*D/2)**2+Vp
Z=F('1.252e-28'); assert Z*Z>(D/2)**6+15*(D/2)**4*Vx+45*(D/2)**2*Vx**2+15*Vx**3
cs,rt=F('8.2e-11'),F('0.000105'); assert cs**2>2*Dp/(3*m*m) and rt*rt>tau
move=fu/hl*(ou**2*tau**3*X/6+tau**2*P/(2*m)+fu*tau**3/(3*m)+F(2,5)*cs*tau*tau*rt)
u=fu/hl; wrl=2*pl*R('effective_rabi_Hz'); sqrt3U=F('1.732051'); assert sqrt3U**2>3 and 2*sqrt3U-pl<F('.323')
# Exact second Dyson coefficient pi-2 sqrt(3), third-order unitary remainder.
freeze=F('.323')/wrl**2*(u*u*Y+u*dr*X+dr*dr/4)+tau**3/6*(u**3*Z+3*u*u*dr/2*Y+3*u*(dr/2)**2*X+(dr/2)**3)
eps=(2*L-2)*(freeze+2*move)
Vlo=1-lamU-2*eps-2*badU
Fjoint=1-lamU/4-n0-Dp*T/(2*m*hl*ol)-eps-badU/2
assert eps<F('.00116') and Vlo>F('.9918') and Fjoint>F('.9963')
# Heralded parity outcomes. exp(-D^2/(8*x0^2)) < 1/1000000 via e^x>=x^2/2.
sep=D*D/(8*x0sqU); assert sep**2/2>10**6
pmin=F('.5')-F('0.0000005')-F('.061'); assert F('.061')**2>1-Fjoint
Fcat=1-(1-Fjoint)/pmin; assert Fcat>F('.9915')
# Finite ideal Gaussian preparation, rational exponential upper bounds.
eta,k,K=F('.9999'),F('.5'),F(1000)
vstarU=F('.50002501'); assert 4*eta*vstarU**2>1 and 8*eta*k*F('.5')>F('1.999')
def exp_lower(x,n): return sum((x**j/F(math.factorial(j)) for j in range(n+1)),F(0))
v5r=1/exp_lower(F('9.995'),50); v10r=1/exp_lower(F('19.99'),65)
v5=vstarU*(1+v5r)/(1-v5r); v10=vstarU*(1+v10r)/(1-v10r)
w10=2*eta*k/K*(F(208367)**2/exp_lower(F(10000),5)+v5*v5)
assert v5<F('.5001') and v10<F('.500026') and w10<F('.000251')
assert v10+w10-F('.5')<F('.001')
# Apertured permanent-magnet shell, rigorous harmonic coefficient/tail estimates.
a=R('magnet_inner_radius_m'); b=R('magnet_outer_radius_m'); c=R('axial_aperture_cosine'); B0=R('bias_T'); assert b==2*a
lnL=2*sum((F(1,3)**(2*k+1)/F(2*k+1) for k in range(35)),F(0))
lnU=lnL+2*F(1,3)**71/(71*(1-F(1,9)))
k1=c**3;k2=(9*c**5-10*c**3+5*c)/4
M1U=B0/(mu0l*F(2,3)*lnL*k1); M2U=gU/(mu0l*F(6,5)*(1/a-1/b)*k2); Mmax=M1U+M2U
assert Mmax<F('1.042e6')
# polynomial coefficients for Legendre P_l
ps=[[F(1)],[F(0),F(1)]]
for l in range(1,12):
    v=[F(0)]*(l+2)
    for j,z in enumerate(ps[l]): v[j+1]+=F(2*l+1,l+1)*z
    for j,z in enumerate(ps[l-1]): v[j]-=F(l,l+1)*z
    ps.append(v)
def prod_int(v,w):
    return sum((2*x*y*c**(i+j+1)/(i+j+1) for i,x in enumerate(v) for j,y in enumerate(w) if (i+j)%2==0),F(0))
x=F('0.0411'); errs=[F(0)]*3
for l in range(3,13):
    al=F(2*l+1,2)*(M1U*abs(prod_int(ps[1],ps[l]))+M2U*abs(prod_int(ps[2],ps[l])))
    coeff=mu0u*al*F(l+1,2*l+1)*(1-F(1,2)**(l-1))/(l-1)
    for k in range(1,4): errs[k-1]+=coeff*math.prod(range(l-k+1,l+1))*x**(l-k)/a**(k-1)
# |a_l| <= (2l+1) Mmax. For l>=13 ratios of majorants < .06 for k<=3.
for k in range(1,4):
    l=13; term=mu0u*Mmax*F(l+1,l-1)*math.prod(range(l-k+1,l+1))*x**(l-k)/a**(k-1)
    assert x*F(l+2,l+1)*F(l+1,l-k+1)<F('.06')
    errs[k-1]+=term/(1-F('.06'))
assert errs[0]<F('18e-6') and errs[1]<118 and errs[2]<F('5.2e8')
# Upper axial curvature for nominal scalar susceptibility in |r|<=0.411 um.
stiffCap=chi*m/rho/mu0l*((gU+errs[1])**2+(B0+gU*a*x+errs[0])*errs[2])/(m*ol**2)
assert stiffCap<F('.57')
# floating independent checks: oscillator, gas integral, spin pulses, magnet coefficients
mf,Df,frf,om,ff,hb,Tf=map(float,(m,D,fr,2*math.pi*float(fr),fu,hl,T))
# use closed dimensionless arcs
qarr=np.array(qs); yarr=np.array(ys); dt=math.pi/om
path=lambda j,t:Df/(2*L)*(yarr[j]+(qarr[j]-yarr[j])*np.cos(om*t))
vel=lambda j,t:-Df*om/(2*L)*(qarr[j]-yarr[j])*np.sin(om*t)
Aa=sum(quad(lambda t:path(j,t)**2,0,dt,epsabs=1e-31)[0] for j in range(2*L))
Bb=sum(quad(lambda t:vel(j,t)**2,0,dt,epsabs=1e-26)[0] for j in range(2*L))
assert abs(Aa/float(A)-1)<1e-13 and abs(Bb/float(Bupper)-1)<1e-13
# isotropic elastic-scattering kernel, flux-weighted Maxwell velocities.
def gas_kernel(z): return 0 if z==0 else 1-dawsn(z)/z
for z in [.02,.3,1,4,8,20]:
    s=quad(lambda v:2*v**3*math.exp(-v*v)*np.sinc(z*v/math.pi)**2,0,10,epsabs=1e-12,limit=500)[0]
    assert abs(s-dawsn(z)/z)<2e-11
rate=float(Pg)/(float(kb)*float(Tg))*math.pi*(3*mf/(4*math.pi*float(rho)))**(2/3)*math.sqrt(8*float(kb*Tg)/(math.pi*float(mg)))
z=Df*math.sqrt(2*float(mg*kb*Tg))/hb
lgas=rate*sum(quad(lambda t:gas_kernel(z*abs(path(j,t))/Df),0,dt,epsabs=1e-13)[0] for j in range(2*L))
assert lgas<=rate*Tf
# static frozen detuning composite pulse: compare exact 2x2 propagators with rigorous quadratic bound.
sx=np.array([[0,1],[1,0]],complex); sz=np.diag([1.,-1.]); wr=2*math.pi*float(R('effective_rabi_Hz')); U0=-1j*sx
worst=0.
for xpos in np.linspace(-Df/2,Df/2,101):
    delta=ff*xpos/hb+float(dr)/2; U=np.eye(2,dtype=complex)
    for angle,sign in [(7*math.pi/3,1),(5*math.pi/3,-1),(math.pi/3,1)]:
        U=expm(-1j*(sign*wr*sx/2-delta*sz)*(angle/wr))@U
    err=np.linalg.norm(U-U0,2); worst=max(worst,err)
    assert err<=abs(math.pi-2*math.sqrt(3))*(delta/wr)**2+(abs(delta)*float(tau))**3/6+1e-12
# plot and output
ss=np.linspace(0,dt,101); tt=np.concatenate([j*dt+ss for j in range(2*L)]); dd=np.concatenate([path(j,ss) for j in range(2*L)])
fig,ax=plt.subplots(figsize=(7,3.5));ax.plot(tt*1e3,dd*1e9,label='Separation');ax.axvline(Tf*500,ls='--',lw=.8);ax.set(xlabel='Time (ms)',ylabel='Signed separation (nm)');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(p/'r9_echo.pdf');plt.close(fig)
out={'scope':'Synthetic reduced model; Fraction bounds separate from floating cross-checks', 'exact_bounds':{k:float(v) for k,v in {'force_upper_N':fu,'gradient_upper_T_per_m':gU,'diamagnetic_ratio_upper':stiffU,'gas_rate_upper_per_s':rateU,'diffusion_log_loss_upper':lamU,'bad_event_probability_upper':badU,'pulse_trace_distance_upper':eps,'visibility_lower':Vlo,'peak_joint_fidelity_lower':Fjoint,'heralded_each_parity_fidelity_lower':Fcat,'ideal_10s_preparation_occupation_upper':v10+w10-F('.5'),'magnetization_upper_A_m':Mmax,'aperture_field_error_upper_T':errs[0],'aperture_gradient_error_upper_T_m':errs[1],'aperture_hessian_error_upper_T_m2':errs[2],'aperture_axial_stiffness_ratio_upper':stiffCap}.items()},'floating':{'gas_collision_rate_per_s':rate,'gas_exact_log_loss_ideal_pulses':lgas,'pulse_frozen_worst_operator_error':worst,'echo_action_ratio':float(ratio),'A_m2_s':Aa,'B_m2_per_s':Bb,'magnetization_M1_A_m':float(M1U),'magnetization_M2_A_m':float(M2U),'aperture_halfangle_deg':math.degrees(math.acos(float(c))),'thermal_Q_reference_for_99pct':1.9403061609867861e12*float(ratio)},'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__}}
(p/'r9_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2)); print('All exact Fraction assertions and floating cross-checks PASS.')
