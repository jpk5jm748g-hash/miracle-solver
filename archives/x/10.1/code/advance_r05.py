"""R05 exact reduced open-port and finite-pump energy benchmarks.
All dimensional material inputs are inherited R03/R04 model values, not measurements.
No 3D open-domain discretization or atomistic inference is represented by these tests.
"""
import json, math, pathlib, platform, sys
import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parents[1]
prev=json.loads((P/'data/r04_results.json').read_text()); phase=json.loads((P/'data/r04_phase.json').read_text())[-1]
mat=json.loads((P/'data/r03_results.json').read_text())['material']
rho=mat['rho_kg_m3']; M=(mat['lambda_GPa']+2*mat['mu_GPa'])*1e9; eta_v=mat['eta_lambda_Pas']+2*mat['eta_mu_Pas']; v=math.sqrt(M/rho)
f0=phase['beat_Hz']; fs=phase['carrier_Hz']; fp=fs-f0; h=6.62607015e-34
w0=2*np.pi*f0; lam=v/f0; Z0=math.sqrt(rho*M)
# Exact scalar bar/plane-wave model: complex modulus M-i omega eta_v; leads are lossless.
# state y=(u, (MA u')/(i omega Z0 A0)); constant-area segments with continuity of y.
def port(f,L,Aratio=4.,Amatch=2.,viscosity=eta_v):
    w=2*np.pi*f; Mc=M-1j*w*viscosity; k=w*np.sqrt(rho/Mc); Z=Amatch*np.sqrt(rho*Mc)/Z0
    c=np.cos(k*L); s=np.sin(k*L); H=np.array([[c,1j*s/Z],[1j*Z*s,c]])
    r,t=np.linalg.solve(np.column_stack((H@np.array([1.,-1.]),-np.array([1.,Aratio]))),-H@np.array([1.,1.]))
    u0=1+r; y0=1-r
    ap=(u0+y0/Z)/2; am=(u0-y0/Z)/2
    # mean viscous dissipation = eta_v A omega²/2 integral |u'|²; incident power = Z0 A0 omega²/2.
    loss=viscosity*Amatch/Z0*quad(lambda xi: abs(1j*k*(ap*np.exp(1j*k*xi*L)-am*np.exp(-1j*k*xi*L)))**2*L,0,1,epsabs=1e-9,epsrel=1e-11)[0]
    refl=abs(r)**2; trans=Aratio*abs(t)**2
    return dict(R=float(refl),T=float(trans),A=float(loss),ledger=float(abs(1-refl-trans-loss)))
q=port(f0,lam/4); bare=port(f0,0); ideal=port(f0,lam/4,viscosity=0)
opt=minimize_scalar(lambda x:-port(f0,x*lam)['T'],bounds=(.1,.4),method='bounded',options={'xatol':1e-13}); optL=opt.x*lam; best=port(f0,optL)
# sensitivity of one deliberately chosen 4:1 impedance step. No fabrication tolerance known.
fsweep=np.linspace(.8,1.2,401); traces=[port(f*f0,optL) for f in fsweep]
lsweep=np.linspace(.8,1.2,201); lens=[port(f0,x*optL) for x in lsweep]
# Verify exact lossless quarter-wave and positive power ledger over many independent examples.
rng=np.random.default_rng(20261203); max_ledger=0.; min_abs=1.
for _ in range(300):
    rr=10**rng.uniform(-1,1); xx=port(f0*rng.uniform(.7,1.3),lam*rng.uniform(0,.6),rr,np.sqrt(rr),eta_v*rng.uniform(0,3));max_ledger=max(max_ledger,xx['ledger']);min_abs=min(min_abs,xx['A'])
assert max_ledger<1e-10 and min_abs>=0 and abs(ideal['T']-1)<1e-12
# Exact finite triad net optical-consumption optimum; cyclic Hz rates, common 2pi cancels.
ki=1e6; gi=phase['gamma_i_modal_Hz']; delta=abs(phase['detuning_Hz']); g0=phase['g0_Hz']
def netopt(G,kpi,eps,ki=ki,gi=gi,delta=delta):
    a=(fs/f0)*ki/(4*G**2); b=(fs/f0)*ki*delta**2/G**2+(fp/f0)*kpi/eps
    D=a*gi**2+gi+b; x=math.sqrt(D/a); bound=1/(1+2*a*gi+2*math.sqrt(a*D)); direct=x/(a*(gi+x)**2+gi+x+b)
    return dict(bound=bound,optimal_external_Hz=x,loaded_Hz=gi+x,check_error=abs(bound-direct),pump_loss_Hz=kpi,occupation_ratio_cap=eps)
rows=[]
for old in prev['detuned_optimum']:
    G=old['G_Hz']; N=old['pump_photons']; heat=[]
    for kabs in (1.,1e3,1e6):
        pa=2*np.pi*kabs*h*fp*N; heat.append(dict(absorption_line_Hz=kabs,pump_heat_W=pa,conductance_W_K_for_0p1K=pa/.1))
    rows.append(dict(quantum_target=old['eta'],G_Hz=G,Np=N,heat=heat,net=[netopt(G,kl,eps) for kl in (1.,1e3,1e6) for eps in (.01,1.)]))
# Exact inversion of the optimized net-energy bound at a specified target.
def required_net(target,kpi,eps):
    s=1/target-1; a0=fs/f0*ki/4; b0=fs/f0*ki*delta**2; c=fp/f0*kpi/eps; D=(s+1)*gi+c
    X=2*(a0*D+math.sqrt((a0*D)**2+s*s*a0*b0))/s**2; G=math.sqrt(X); rr=netopt(G,kpi,eps)
    return dict(target=target,G_Hz=G,pump_photons=(G/g0)**2,loaded_acoustic_Hz=rr['loaded_Hz'],check_error=abs(rr['bound']-target),pump_loss_Hz=kpi,occupation_ratio_cap=eps)
net_targets=[required_net(t,kp,.01) for t in (.9,.99,.999) for kp in (1.,1e3,1e6)]
assert max(r['check_error'] for r in net_targets)<1e-12
# Invert exact target bound for maximum intrinsic signal loss at the R04 99% G.
G99=prev['detuned_optimum'][2]['G_Hz']; s99=1/.99-1; a99=fs/f0/(4*G99**2); b99=fs/f0*delta**2/G99**2
signal_loss_targets=[]
for kp in (0.,1.,1e3,1e6):
    D=(s99+1)*gi+fp/f0*kp/.01; E=s99**2/(4*a99); k=2*E/(D+math.sqrt(D*D+4*b99*E)); check=netopt(G99,kp,.01,ki=k)['bound']; assert abs(check-.99)<1e-12
    signal_loss_targets.append(dict(pump_loss_Hz=kp,max_signal_loss_Hz=k,check=check))
# Finite triad independent actual flux reconstruction at optimum; arbitrary amplitudes supplied by drives, not stability claim.
max_balance=0.; max_opt_err=0.; worst_ratio=0.
for _ in range(300):
    G=10**rng.uniform(5,10); kl=10**rng.uniform(0,6); eps=10**rng.uniform(-4,0); optn=netopt(G,kl,eps); x=optn['optimal_external_Hz']; gamma=gi+x; Np=(G/g0)**2; Nb=eps*Np; Ns=Nb*((gamma/2)**2+delta**2)/G**2
    # Steady state net incident-minus-outgoing number fluxes from exact steady Manley-Rowe.
    Js=2*np.pi*(ki*Ns+gamma*Nb); Jp=2*np.pi*(kl*Np-gamma*Nb)
    acoustic=2*np.pi*f0*x*Nb; rhs=2*np.pi*(fs*ki*Ns+fp*kl*Np+f0*gamma*Nb); lhs=fs*Js+fp*Jp
    max_balance=max(max_balance,abs(lhs-rhs)/rhs); max_opt_err=max(max_opt_err,abs(acoustic/rhs-optn['bound']));
    for k in (.3,3):
        xx=x*k; bound=xx/((fs/f0)*ki*((gi+xx)**2/4+delta**2)/G**2+gi+xx+(fp/f0)*kl/eps);worst_ratio=max(worst_ratio,bound/optn['bound'])
assert max_balance<1e-10 and max_opt_err<1e-12 and worst_ratio<=1+1e-12
# Check residual-to-port certificate for random passive networks (complex matrices).
max_res_ratio=0.; max_true_err=0.
for n in (4,8,16):
    for _ in range(40):
        W=rng.normal(size=(n,n+3))+1j*rng.normal(size=(n,n+3)); D=W@W.conj().T+.2*np.eye(n)
        H=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); H=(H+H.conj().T)/2; A=D/2+1j*H
        b=rng.normal(size=n)+1j*rng.normal(size=n); x=np.linalg.solve(A,b); xh=x+1e-4*(rng.normal(size=n)+1j*rng.normal(size=n)); r=b-A@xh; err=np.linalg.norm(W.conj().T@(x-xh)); cert=2*math.sqrt(max(0,np.vdot(r,np.linalg.solve(D,r)).real));max_res_ratio=max(max_res_ratio,err/cert);max_true_err=max(max_true_err,err)
assert max_res_ratio<=1+1e-12
result=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),scope='Exact 1D scalar open lead and finite three-mode model only; no full-device certification.',port=dict(f_Hz=f0,v_m_s=v,lambda_um=lam*1e6,viscosity_Pas=eta_v,area_ratio=4,matching_area_ratio=2,quarter_wave_um=lam/4*1e6,opt_length_um=optL*1e6,unmatched=bare,lossless=ideal,quarter_wave=q,optimized=best,max_300_energy_ledger=max_ledger,min_300_absorption=min_abs,frequency_pm_10pct=[port(f0*.9,optL),port(f0*1.1,optL)],length_pm_10pct=[port(f0,optL*.9),port(f0,optL*1.1)]),energy=dict(frequency_ratio=f0/fs,rows=rows,net_targets=net_targets,signal_loss_targets=signal_loss_targets,max_300_ledger=max_balance,max_300_optimum_error=max_opt_err,max_offopt_ratio=worst_ratio),residual=dict(samples=120,max_actual_over_bound=max_res_ratio,max_port_error=max_true_err))
(P/'data/r05_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
fig,ax=plt.subplots(1,2,figsize=(9,3.5));ax[0].plot(fsweep,[r['T'] for r in traces],label='Transmission');ax[0].plot(fsweep,[r['R'] for r in traces],label='Reflection');ax[0].plot(fsweep,[r['A'] for r in traces],label='Viscous loss');ax[0].set(xlabel='Frequency / design frequency',ylabel='Power fraction',ylim=(-.01,1.04));ax[0].legend(fontsize=8);ax[0].grid(alpha=.25)
for kl in (1,1e3,1e6):
    z=np.geomspace(1e5,1e10,200);ax[1].loglog(z/1e6,[netopt(G,kl,.01)['bound'] for G in z],label=f'Pump loss {kl:g} Hz')
ax[1].set(xlabel='Coherent coupling G / 2π (MHz)',ylabel='Net optical-consumption efficiency bound');ax[1].legend(fontsize=8);ax[1].grid(alpha=.25);fig.tight_layout();fig.savefig(P/'figures/r05_open_energy.pdf');plt.close(fig)
