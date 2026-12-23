"""Analytic model evaluations and independent floating-point checks. No external solver."""
import json, pathlib, math, platform, sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.integrate import solve_ivp
import scipy, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parents[1]
phase=json.loads((P/'data/r04_phase.json').read_text()); shape=json.loads((P/'data/r04_shape.json').read_text()); inter=json.loads((P/'data/r04_interface.json').read_text()); row=phase[-1]
# All rates for transmission are cyclic Hz. Ratios unchanged by 2pi.
ki=1e6; gi=row['gamma_i_modal_Hz']; delta=abs(row['detuning_Hz']); g0=row['g0_Hz']; fs=row['carrier_Hz']; fb=row['beat_Hz']; fp=fs-fb; h=6.62607015e-34; rho=2200.; v=math.sqrt(78.5e9/rho); R=.0029811516998509003; tau=.00016/(31.2e9); floor=tau*(2*math.pi*fb)**2/(2*math.pi)

def opt(C,d):
    s=math.sqrt(1+C+d*d); x=1+s;return C/(C+2*x),x

def target(eta,d):
    t=eta/(1-eta);return 2*t*(1+t+math.sqrt((1+t)**2+d*d))
res=[]
for eta in [.5,.9,.99,.999]:
    C=target(eta,2*delta/gi); G=math.sqrt(C*ki*gi/4); N=(G/g0)**2; achieved,x=opt(C,2*delta/gi); gamma=x*gi; r=G*G*gamma/((gamma/2)**2+delta*delta); ke=ki+r; da=G*G*delta/((gamma/2)**2+delta*delta)
    res.append(dict(eta=eta,C0=C,G_Hz=G,pump_photons=N,loaded_acoustic_Hz=gamma,kappa_e_Hz=ke,delta_a_Hz=da,pump_stored_J=h*fp*N,heat_W_per_abs_linewidth_Hz=2*math.pi*h*fp*N,check=achieved))
# Independent minimization of the original scattering function for randomly sampled parameters.
rng=np.random.default_rng(271828); errs=[]
for _ in range(100):
    C=10**rng.uniform(-2,4);d=10**rng.uniform(-3,2);G=math.sqrt(C)/2;delta0=d/2; e,x=opt(C,d); r=G*G*x/((x/2)**2+delta0**2); ke=1+r; da=G*G*delta0/((x/2)**2+delta0**2)
    def fn(y):
        ge,kee=np.exp(y[:2]);D=((1+kee)/2-1j*y[2])*((1+ge)/2-1j*delta0)+G*G
        return kee*ge*G*G/abs(D)**2
    direct=fn([math.log(x-1),math.log(ke),da]);errs.append(abs(e-direct))
    search=minimize(lambda z:-fn(z),[math.log(x-1)+.2,math.log(ke)-.2,da+.1],method='BFGS',options={'gtol':1e-10});assert -search.fun<=e+1e-9
# Directional ring two couplers: exact geometric sum and passive bound.
ringerr=0; ringratio=0
for _ in range(1000):
    a1,a2,t1,t2=rng.uniform(0,1,4);phi=rng.uniform(-np.pi,np.pi);A=a1*a2*t1*t2*np.exp(1j*phi);T=a1*a1*(1-t1*t1)*(1-t2*t2)/abs(1-A)**2
    ringratio=max(ringratio,T/(a1*a1)); ringerr=max(ringerr,abs(T-a1*a1*(1-t1*t1)*(1-t2*t2)*abs(1/(1-A))**2))
assert ringratio<=1+1e-12
ports=[]
for label,linewidth in [('viscosity_floor_at_beat',floor),('projected_candidate',gi),('hypothetical_100Hz',100.)]:
    alpha=2*math.pi*linewidth/v; rr=dict(label=label,line_Hz=linewidth,alpha_per_m=alpha,decay_length_um=1e6/alpha,log10_roundtrip_survival=-alpha*2*math.pi*R/math.log(10))
    for eta in [.9,.99,.999]:
        # For matched coupler and equal attenuation in two guides, solve exact optimal transfer.
        def val(z):return (z*z/(z*z+.25))*math.exp(-math.atan(2*z)/z)
        z=brentq(lambda z:val(z)-eta,1e-5,1e7); K=z*alpha; L=math.atan(2*z)/K
        rr[str(eta)]=dict(max_transport_um=-math.log(eta)/alpha*1e6,min_K_per_m=K,opt_coupling_length_um=L*1e6,K_over_alpha=z)
    ports.append(rr)
# Global incremental stability of resonant finite-signal triad plus lumped thermal state, dimensionless example.
A,Pd,B,g=1.,.8,.6,.4; a0=.02; p0=3.; b0=-1j*g*p0*a0/B; eq=np.array([a0,p0,b0],complex); F=np.array([(A+g*g*p0*p0/B)*a0,(Pd-g*g*a0*a0/B)*p0,0.]); u,vv=.25,1.; w=np.array([u+vv,u,vv]); Q=np.diag(w*np.array([A,Pd,B])); Q[0,1]=Q[1,0]=-vv*g*abs(b0)/2; Q[0,2]=Q[2,0]=-u*g*abs(p0)/2; Q[1,2]=Q[2,1]=-(u+vv)*g*abs(a0)/2
margin=np.linalg.eigvalsh(Q/np.sqrt(w[:,None]*w[None,:]))[0]; xi=np.array([.015,.02,.005]); hc=np.array([.004,.004,.004]); rt=.5; theta0=(hc@abs(eq)**2)/rt; FW=np.linalg.norm(np.sqrt(w)*F); rad=1.01*FW/min(A,Pd,B); cap=rad/np.sqrt(w); cc=np.linalg.norm(np.sqrt(w)*xi*eq); dd=np.linalg.norm(hc*(cap+abs(eq))/np.sqrt(w)); assert margin>0 and cc*dd<margin*rt

def rhs(t,z):
    zz=z[:6:2]+1j*z[1:6:2];a,p,b=zz;th=z[6]; dz=-np.array([A,Pd,B])*zz-1j*xi*(th-theta0)*zz-1j*g*np.array([p*b,a*b.conjugate(),a*p.conjugate()])+F
    out=np.zeros(7);out[:6:2]=dz.real;out[1:6:2]=dz.imag;out[6]=-rt*th+hc@abs(zz)**2;return out
z0=np.zeros(7); z0[:6:2]=eq.real;z0[1:6:2]=eq.imag;z0[6]=theta0; maxeq=np.linalg.norm(rhs(0,z0));maxfinal=0.
for _ in range(50):
    initial=rng.normal(0,3,7); initial[6]=abs(initial[6]);sol=solve_ivp(rhs,[0,65],initial,rtol=1e-9,atol=1e-10);assert sol.success;maxfinal=max(maxfinal,np.linalg.norm(sol.y[:,-1]-z0))
result=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),scope='Rounded finite-model inputs; no physical port or material certificate.',detuned_optimum=res,detuned_direct_error=max(errs),ring_max_ratio=ringratio,ring_identity_error=ringerr,ports=ports,bulk_velocity_m_s=v,energy_ratio=fb/fs,global_stability=dict(w=w.tolist(),margin=margin,thermal_c=cc,thermal_d=dd,thermal_r=rt,ratio=cc*dd/(margin*rt),equilibrium_residual=maxeq,max_50_final_error=maxfinal,absorbing_radius=rad))
(P/'data/r04_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
# Figure: convergence diagnostics for distinct mathematical quantities, no false enclosure.
fig,ax=plt.subplots(1,2,figsize=(9,3.4));x=np.array([r['step_um'] for r in shape]);ax[0].loglog(x,[r['surface_gap_relative'] for r in shape],'o-',label='one-sided surface gap');ax[0].loglog(x,[r['volume_fd_relative'] for r in shape],'s-',label='volume vs finite difference');ax[0].loglog(x,[r['volume_extension_gap_relative'] for r in shape],'^-',label='two volume extensions');ax[0].set(xlabel='Optical cell size (µm)',ylabel='Relative discrepancy');ax[0].legend(fontsize=7);ax[0].grid(alpha=.2);x=[r['step_um'] for r in inter];ax[1].loglog(x,[r['surface_difference_Hz'] for r in inter],'o-',label='one-sided surface gap');ax[1].loglog(x,[r['extension_difference_Hz'] for r in inter],'s-',label='two volume extensions');ax[1].loglog(x,[r['volume_surface_mean_difference_Hz'] for r in inter],'^-',label='volume vs surface mean');ax[1].set(xlabel='Optical cell size (µm)',ylabel='Mixed coupling discrepancy (Hz)');ax[1].legend(fontsize=7);ax[1].grid(alpha=.2);fig.tight_layout();fig.savefig(P/'figures/r04_interface.pdf');plt.close(fig)
