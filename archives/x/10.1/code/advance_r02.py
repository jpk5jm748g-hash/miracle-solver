"""R02: exact-model evaluation, symbolic checks, vector Fourier benchmarks.
Run at any location. No experimental, curved-vector FEM, or ab initio result.
"""
import math as m, json, platform, sys, fractions, pathlib
import numpy as np
import scipy
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import minimize_scalar, brentq
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fractions import Fraction as F
P=pathlib.Path(__file__).resolve().parents[1]; (P/'data').mkdir(exist_ok=True); (P/'figures').mkdir(exist_ok=True)
# fixed R01 values, rounded material inputs, not uncertainty intervals
c=299792458.; hh=6.62607015e-34; hb=hh/(2*m.pi); kb=1.380649e-23
rho=2201.; n=1.44444; v=5945.6; M=rho*v*v; K=35.4e9; alpha=0.52e-6; beta=3*K*alpha; T=298.15; kt=1.3; Cv=kt/7.5e-7-T*beta**2/K
r=20e-6; R=.0005; L=2*m.pi*R; A=m.pi*r*r; V=L*A; E=1e-8; sig=5e-6; wave=1550e-9; f0=c/wave; fm=11e9; om=2*m.pi*fm
ki,gi,G=6.,42.,39.; C0=4*G*G/(ki*gi); s=m.sqrt(1+C0); eta=(s-1)/(s+1); ke=ki*s; ge=gi*s; a=(ki+ke)/2; b=(gi+ge)/2; di=2*m.pi*.1e6
ratio=T*beta**2/(M*Cv+T*beta**2)
# Exact symbolic thermal Lyapunov solution. Verify all equations, not merely a sample.
w,h,d,D=sp.symbols('w h d D',positive=True)
xx,xy,xz,yy,yz,zz=sp.symbols('xx xy xz yy yz zz')
AA=sp.Matrix([[0,-w,0],[w,-d,-h],[0,h,-D]])
PP=sp.Matrix([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
expr=AA.T*PP+PP*AA+sp.diag(0,1,0)
sol=sp.solve(list(expr),[xx,xy,xz,yy,yz,zz]); assert all(sp.factor(e.subs(sol))==0 for e in expr)
expected=h*h/(D*d*d+(D*D+h*h+w*w)*d+D*h*h)
assert sp.factor(2*sol[zz]-expected)==0
# Symbolic quartic stability and cubic thermal feedback identities
z,aa,bb,ww,vv,gg=sp.symbols('z aa bb ww vv gg',real=True)
AA4=sp.Matrix([[-aa,ww,0,0],[-ww,-aa,-2*gg,0],[0,0,-bb,vv],[-2*gg,0,-vv,-bb]])
assert sp.expand((z*sp.eye(4)-AA4).det()-(((z+aa)**2+ww**2)*((z+bb)**2+vv**2)-4*gg**2*ww*vv))==0
rr,HH,pp,xi,dd=sp.symbols('rr HH pp xi dd',real=True)
AT=sp.Matrix([[-aa,dd,0],[-dd,-aa,-xi*pp],[2*HH*pp,0,-rr]])
assert sp.expand((z*sp.eye(3)-AT).det()-((z+rr)*((z+aa)**2+dd**2)+2*HH*pp**2*xi*dd))==0
# Rational certificates for stipulated decimals (not physical material intervals)
rhoQ=F(2201); vQ=F('5945.6'); TQ=F('298.15'); KQ=F('35.4e9'); betaQ=3*KQ*F('0.52e-6'); CvQ=F('1.3')/F('7.5e-7')-TQ*betaQ**2/KQ; MQ=rhoQ*vQ**2
rQ=TQ*betaQ**2/(MQ*CvQ+TQ*betaQ**2)
scale=10**16; lower=F((rQ*scale).numerator//(rQ*scale).denominator,scale); upper=lower+F(1,scale); assert lower<=rQ<upper
s2=F(1)+F(4*39**2,6*42); N=10**12; lo=F(m.isqrt((s2*N*N).numerator//(s2*N*N).denominator),N); hi=lo+F(1,N); assert lo*lo<=s2<hi*hi
elo=(lo-1)/(lo+1); ehi=(hi-1)/(hi+1)
cert={'thermal_coupling_factor_interval':[str(lower),str(upper)],'eta_r01_interval':[str(elo),str(ehi)],'eta_r01_float_endpoints':[float(elo),float(ehi)],'exact_thermal_factor':str(rQ),'C0_for_eta99':str(4*F('0.99')/(1-F('0.99'))**2),'C0_for_eta999':str(4*F('0.999')/(1-F('0.999'))**2)}
# Periodic box vector symbols: transverse Maxwell and full isotropic elastic Christoffel matrix.
mu=.75*(M-K); lam=K-2*mu/3
maxres=0.; maxeval=0.; maxtrans=0.; maxeig=0.; rng=np.random.default_rng(20261130)
for q in rng.normal(size=(1000,3)):
    q/=np.linalg.norm(q); Q=np.outer(q,q); I=np.eye(3); em=I-Q; el=(mu*I+(lam+mu)*Q)/M
    ev=np.linalg.eigvalsh(el); ee=np.linalg.eigvalsh(em)
    maxeval=max(maxeval,np.max(abs(ev-np.array([mu/M,mu/M,1.])))); maxeig=max(maxeig,np.max(abs(ee-np.array([0.,1.,1.]))))
    maxres=max(maxres,np.linalg.norm(el@q-q),np.linalg.norm(em@q)); maxtrans=max(maxtrans,np.linalg.norm(em@q))
# Phase matching in an unrolled single nondispersive family, optical s=+m, p=-(m-1)
mode=round((c/(n*v)+1)/2); Rnew=mode*wave/(2*m.pi*n); q=(2*mode-1)/Rnew; fB=q*v/(2*m.pi); fsr=c/(2*m.pi*n*Rnew); delta=fB-fsr; n_req=c/(v*(2*mode-1)); Rmatch=mode*wave/(2*m.pi*n_req)
# Same volume cross-section used for plane-wave normalization. Off-resonant at fixed n.
p12=.27; p11=.12; Vnew=2*m.pi*Rnew*A; u_zpf=m.sqrt(hb/(2*rho*Vnew*(2*m.pi*fB))); g0_bulk=m.sqrt((2*m.pi*f0)*(2*m.pi*(f0-fsr)))/2*n*n*p12*q*u_zpf/(2*m.pi)
# Numeric 3D quadrature of exact Fourier overlap on dimensionless periodic grid (avoid alias with low integer modes),
# and exact discrete convolution selection rules. Actual high angular indices are evaluated analytically.
Ngrid=32; x=2*m.pi*np.arange(Ngrid)/Ngrid; ms,mp=5,-4; mq=ms-mp
zmatch=np.mean(np.exp(1j*(mp+mq-ms)*x)); zmiss=np.mean(np.exp(1j*(mp+mq+1-ms)*x));
# An independent direct Lyapunov solve at q values with nontrivial diffusion, dimensionless scale for conditioning.
lyaperr=0.; lyapabs=0.
for q0 in np.logspace(3,8,25):
    w0=v*q0; h0=q0*beta*m.sqrt(T/(rho*Cv)); D0=kt/Cv*q0*q0; d0=2*di; A3=np.array([[0,-w0,0],[w0,-d0,-h0],[0,h0,-D0]])/w0
    P3=solve_continuous_lyapunov(A3.T,-np.diag([0.,1.,0.])); actual=2*di*P3[2,2]/w0
    ref=di*h0*h0/(D0*d0*d0+(D0*D0+h0*h0+w0*w0)*d0+D0*h0*h0); lyapabs=max(lyapabs,abs(actual-ref)); lyaperr=max(lyaperr,abs(actual-ref)/ref)
# All-time exact thermal work; direct 3D vector Fourier reduction for Gaussian initial heat.
def model(shape, Nlist, de=None):
    lengths=(L,) if shape==1 else (L,m.sqrt(A),m.sqrt(A)); Ns=tuple(Nlist); bdim=np.array([2*m.pi*sig/l for l in lengths]); axes=[np.arange(-N,N+1)*2*m.pi/l for N,l in zip(Ns,lengths)]; qq2=sum(t*t for t in np.meshgrid(*axes,indexing='ij',sparse=True)); q2=qq2.ravel(); weights=np.exp(-sig**2*q2); pref=E*E/(2*V*Cv*T)
    # upper bound omitted Gaussian sum by one-dimensional integral comparison, stable union bound
    ss=[]; tail=[]
    for b0,N in zip(bdim,Ns):
        ss.append(float(np.exp(-(b0*np.arange(-N,N+1))**2).sum())); tail.append(m.sqrt(m.pi)/b0*m.erfc(b0*N))
    tailbound=pref*sum(tail[j]*m.prod(ss[k]+tail[k] for k in range(shape) if k!=j) for j in range(shape))
    nz=q2>0; q2=q2[nz]; weights_n=weights[nz]; w2=v*v*q2; h2=beta**2*T/(rho*Cv)*q2; Dv=kt/Cv*q2; AA=Dv**2+h2+w2
    def evalde(de):
        d=di+de; eta_q=de*h2/(Dv*d*d+AA*d+Dv*h2); return pref*float(weights_n@eta_q)
    optmode=np.sqrt(di*di+AA*di/Dv+h2)
    # Any aggregate optimum lies within the interval between individual modal optima;
    # numerical stationary candidate only; exact envelope is a rigorous upper bound at fixed truncation.
    opt=minimize_scalar(lambda x:-evalde(m.exp(x)),bounds=(m.log(float(optmode.min())),m.log(float(optmode.max()))),method='bounded',options={'xatol':1e-9})
    assert optmode.max()**2 < 3*optmode.min()**2 # aggregate strict concavity in stationary bracket
    optimum=m.exp(opt.x); total=pref*float(weights.sum()); envelope=pref*float(weights_n@(optmode*h2/(Dv*(di+optmode)**2+AA*(di+optmode)+Dv*h2)))
    return {'N':Ns,'available_J':total,'tail_bound_J':tailbound,'equal_load_out_J':evalde(di),'equal_load_efficiency':evalde(di)/E,'best_sampled_load_Hz':optimum/(2*m.pi),'best_sampled_out_J':evalde(optimum),'best_sampled_efficiency':evalde(optimum)/E,'modal_envelope_upper_J':envelope+ratio*tailbound,'coupling_bound_J':ratio*(total-pref+tailbound),'grid_modes':int(weights.size),'finite_unique_max_by_concavity':True,'finite_optimum_bracket_Hz':[float(optmode.min())/(2*m.pi),float(optmode.max())/(2*m.pi)]}, evalde
res1,fun1=model(1,(1024,)); conv3=[]
for N in [128,256,512,1024]:
    rr0,fun3=model(3,(N,12,12)); conv3.append(rr0)
res3=conv3[-1]
# Full non-RWA red-sideband, Markov baths; all rates in cyclic MHz, Nambu order a,b,a†,b†.
W=np.array([[m.sqrt(ke),0,m.sqrt(ki),0],[0,m.sqrt(ge),0,m.sqrt(gi)]],float)
W8=np.block([[W,np.zeros_like(W)],[np.zeros_like(W),W]])
J=np.diag([1.]*4+[-1.]*4)
def nambu(Gx,kix,gix,fx=11000.):
    sx=m.sqrt(1+4*Gx**2/(kix*gix)); kex=kix*sx; gex=gix*sx; ax=(kix+kex)/2; bx=(gix+gex)/2
    Wloc=np.array([[m.sqrt(kex),0,m.sqrt(kix),0],[0,m.sqrt(gex),0,m.sqrt(gix)]]); WL=np.block([[Wloc,np.zeros_like(Wloc)],[np.zeros_like(Wloc),Wloc]])
    H0=np.array([[fx,Gx],[Gx,fx]]); H1=np.array([[0.,Gx],[Gx,0.]])
    drift=np.block([[-np.diag([ax,bx])-1j*H0,-1j*H1],[1j*H1,-np.diag([ax,bx])+1j*H0]])
    eig=np.linalg.eigvals(drift); S8=np.eye(8)-WL.T@np.linalg.solve(-1j*fx*np.eye(4)-drift,WL); return {'G_MHz':Gx,'C0':sx*sx-1,'RWA_eta':(sx-1)/(sx+1),'exact_signal_flux_gain':float(abs(S8[1,0])**2),'anomalous_vacuum_output':float(np.sum(abs(S8[1,4:])**2)),'commutator_defect':float(np.max(abs(S8@J@S8.conj().T-J))),'max_drift_real_MHz':float(eig.real.max()),'G_stability_threshold_MHz':m.sqrt((ax*ax+fx*fx)*(bx*bx+fx*fx)/(4*fx*fx)),'gamma_total_MHz':2*bx,'kappa_total_MHz':2*ax}
nonrwa=[nambu(G,ki,gi),nambu(m.sqrt(39600*ki*gi/4),ki,gi),nambu(m.sqrt(3996000*ki*gi/4),ki,gi)]
# Pump requirements from literature fit, extrapolations not measured. Coupler traveling-wave energy ledger.
g0_exp=396.5; slope=3.605
pump=[]; ports=[]
for target in [eta,.99,.999]:
    Creq=4*target/(1-target)**2; Greq=m.sqrt(Creq*ki*gi/4); Np=(Greq*1e6/g0_exp)**2
    pump.append({'target_eta':target,'C0':Creq,'G_MHz':Greq,'pump_photons':Np,'stored_pump_J':hh*f0*Np,'circulating_pump_W_fit_extrapolation':(Greq/slope)**2,'abs_power_per_abs_linewidth_Hz_W':2*m.pi*hh*f0*Np,'gamma_i_max_MHz_fixed_G_ki':4*G*G/(ki*Creq)})
for Rtest in [R,Rnew]:
    frt=v/(2*m.pi*Rtest); survival=(gi+ge)*1e6*2*m.pi/frt; cap=frt*m.log(2)/(2*m.pi)
    ports.append({'R_m':Rtest,'acoustic_FSR_Hz':frt,'intrinsic_energy_length_m':v/(2*m.pi*gi*1e6),'loaded_energy_length_m':v/(2*m.pi*(gi+ge)*1e6),'log10_roundtrip_survival_loaded':-survival/m.log(10),'log10_one_minus_extraction_per_pass_for_required_external_rate':-ge*1e6*2*m.pi/frt/m.log(10),'half_survival_linewidth_cap_Hz':cap,'gamma_i_Hz_99pct_at_half_survival':cap*.01/2,'Q_i_min_99pct_at_half_survival':fm/(cap*.01/2)})
# Quantum noise, exact entanglement-breaking threshold for passive phase-insensitive channel
noise=[]
for target in [eta,.99,.999]:
    ss=(1+target)/(1-target); nthcrit=ss*target; Tcrit=hh*fm/(kb*m.log1p(1/nthcrit)); Tlow=hh*fm/(kb*m.log1p(1/(.01*nthcrit)))
    noise.append({'eta':target,'s':ss,'EB_threshold_T_K':Tcrit,'T_K_for_Nadd_0p01':Tlow,'Nadd_300K':1/m.expm1(hh*fm/(kb*300))/nthcrit,'Nadd_0p1K':1/m.expm1(hh*fm/(kb*.1))/nthcrit})
# Exact cascade with cap per step and final remainder. Numerically stable geometric expression.
Nstage=int(m.floor(f0/fm)); rem=f0-Nstage*fm
assert rem>0

def cascade(p):
    if p==1: return 1.
    return (fm*p*(-m.expm1(Nstage*m.log(p)))/(1-p)+rem*p**(Nstage+1))/f0
cascade_rows=[]
for target in [.9,.99,.999]:
    success=brentq(lambda x:cascade(1-x)-target,1e-14,.1,xtol=1e-15); pp=1-success
    cascade_rows.append({'target_energy':target,'required_per_stage_success':pp,'failure_per_stage':success,'C0_for_same_stage_model':4*pp/success**2,'computed_energy_fraction':cascade(pp)})
# Curvature bound, scalar only, and simple phase mismatch penalty.
curv=[]
for Rt in [R,Rnew]:
    e=r/Rt; # Neumann scalar ground m: lower m/(R+r); upper constant cross-section trial <= m/R*sqrt(1/(1-e))
    # exact disk integral of 1/(R+x): 2*pi*(R-sqrt(R^2-r^2)); stable form
    trial=m.sqrt(2/(1+m.sqrt(1-e*e)))
    curv.append({'R_m':Rt,'aspect_r_over_R':e,'scalar_frequency_lower_relative':1/(1+e),'constant_cross_section_trial_upper_relative':trial,'scalar_acoustic_frequency_GHz_lower_at_11GHz':11/(1+e)})
Dtot=a*b+G*G; phase_penalty=1/(1+(a*(delta/1e6)/Dtot)**2)
result={'scope':'Fixed-input analytic models; no actual toroidal full-vector FEM or ab initio material certification.','environment':{'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__},'exact_symbolic_checks':{'thermal_gramian':True,'nonrwa_quartic':True,'thermal_feedback_cubic':True},'rational_certificates':cert,'thermal_coupling_factor':ratio,'thermal_1d':res1,'thermal_3d_convergence':conv3,'independent_lyapunov_max_relative_difference':lyaperr,'independent_lyapunov_max_absolute_difference':lyapabs,'vector_symbols':{'elastic_eigenvalue_error':float(maxeval),'maxwell_eigenvalue_error':float(maxeig),'longitudinal_projection_residual':float(maxres),'phase_overlap_matched':float(abs(zmatch)),'phase_overlap_unmatched':float(abs(zmiss)),'shear_speed_m_s':m.sqrt(mu/rho)},'unrolled_phase_match':{'optical_signal_m':mode,'optical_pump_m':-(mode-1),'acoustic_m':2*mode-1,'R_m_at_fixed_n':Rnew,'R_m_at_exact_n':Rmatch,'required_index':n_req,'index_shift':n_req-n,'FSR_Hz':fsr,'acoustic_Hz':fB,'frequency_mismatch_Hz':delta,'R01_loaded_detuning_penalty':phase_penalty,'bulk_plane_wave_g0_Hz':g0_bulk,'zpf_m':u_zpf,'V_m3':Vnew},'curved_scalar_neumann':curv,'non_RWA':nonrwa,'pump':pump,'roundtrip_ports':ports,'noise':noise,'cascade':{'scope':'Upper supremum allowing final residual optical frequency to approach zero; no optical modes certified at low frequencies.','stages_full_shift':Nstage,'remainder_Hz':rem,'upper_at_R01_eta':cascade(eta),'upper_at_stage_eta_0p99':cascade(.99),'upper_at_stage_eta_0p999':cascade(.999),'targets':cascade_rows}}
assert res1['equal_load_out_J']>6.7984e-18 and res1['best_sampled_out_J']<=res1['modal_envelope_upper_J']*(1+1e-13)
assert res3['best_sampled_out_J']<=res3['modal_envelope_upper_J']*(1+1e-13)
assert abs(conv3[-1]['equal_load_out_J']-conv3[-2]['equal_load_out_J'])<=ratio*conv3[-2]['tail_bound_J']+1e-27
assert lyaperr<1e-5 and maxeval<1e-12 and maxeig<1e-12 and maxres<1e-12
assert max(t['commutator_defect'] for t in nonrwa)<1e-10
# Low-loss model target, not a measured device; reported quartz Q is a separate benchmark.
ki_new=1e6; gi_new=100.; target=.99; Cnew=4*target/(1-target)**2; Gnew=m.sqrt(Cnew*ki_new*gi_new/4); snew=(1+target)/(1-target); nnew=(Gnew/g0_bulk)**2
result['low_loss_design_target']={'optical_intrinsic_Hz':ki_new,'acoustic_intrinsic_Hz':gi_new,'G_Hz':Gnew,'optical_external_Hz':ki_new*snew,'acoustic_external_Hz':gi_new*snew,'optical_loaded_Hz':ki_new*(1+snew),'acoustic_loaded_Hz':gi_new*(1+snew),'roundtrip_acoustic_energy_survival':m.exp(-2*m.pi*gi_new*(1+snew)/ports[1]['acoustic_FSR_Hz']),'plane_wave_pump_photons':nnew,'plane_wave_stored_pump_J':hh*f0*nnew,'reported_quartz_2026_linewidth_Hz':12.66e9/247e6,'note':'Design targets are not certified on one material or geometry. Quartz Q is a distinct plano-convex HBAR measurement.'}
(P/'data'/'r02_results.json').write_text(json.dumps(result,indent=2))
# Reproducible figures, axis labels and explicit model scope
xs=np.logspace(3,11,240); ys1=[fun1(2*m.pi*x)/E for x in xs]; ys3=[fun3(2*m.pi*x)/E for x in xs]
plt.figure(figsize=(6.2,3.5)); plt.loglog(xs,ys1,label='1D: transverse-uniform heat'); plt.loglog(xs,ys3,label='3D: Gaussian heat'); plt.xlabel('External velocity damping / $2\\pi$ (Hz)'); plt.ylabel('All-time extracted work / absorbed energy'); plt.grid(alpha=.25,which='both'); plt.legend(); plt.tight_layout(); plt.savefig(P/'figures'/'r02_thermal_load.pdf'); plt.close()
loss=np.logspace(-8,-1,400); vals=[cascade(1-x) for x in loss]; plt.figure(figsize=(6.2,3.5)); plt.semilogx(loss,vals); plt.axhline(.99,ls='--',label='99% net cascade target'); plt.xlabel('Stage failure probability'); plt.ylabel('Ideal cascade energy fraction'); plt.grid(alpha=.25); plt.legend(); plt.tight_layout(); plt.savefig(P/'figures'/'r02_cascade.pdf'); plt.close()
print(json.dumps(result,indent=2))
