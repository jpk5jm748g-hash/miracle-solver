#!/usr/bin/env python3
"""Finite-N canonical initial sampling and original deterministic quartic flow.
Reproducible diagnostic only; not a certified thermodynamic-limit simulation.
HMC here samples *initial* Gibbs configurations and does NOT alter the physical flow.
"""
from pathlib import Path
import json, math
import numpy as np

NU2, OM2, G, T = .64,1.69,.41,1.
SEED=20261105
rng=np.random.default_rng(SEED)

def f(r): return OM2*r+G*r**3
def fp(r):return OM2+3*G*r**2

def potential(q):
    pot=.5*NU2*np.sum(q*q,axis=(1,2,3))
    for a in (1,2,3):
        r=np.roll(q,-1,axis=a)-q
        pot+=np.sum(.5*OM2*r*r +.25*G*r**4,axis=(1,2,3))
    return pot

def gradU(q):
    b=NU2*q.copy()
    for a in (1,2,3):
        r=np.roll(q,-1,axis=a)-q
        fe=f(r)
        b+=np.roll(fe,1,axis=a)-fe
    return b

def total_current(q,p):
    r=np.roll(q,-1,axis=1)-q
    j=-.5*(p+np.roll(p,-1,axis=1))*f(r)
    n=q.shape[1]
    return np.sum(j,axis=(1,2,3))/math.sqrt(n**3)

def lj_current(q,p):
    b=gradU(q)
    r=np.roll(q,-1,axis=1)-q
    te=.5*(b+np.roll(b,-1,axis=1))*f(r) - .5*(np.roll(p,-1,axis=1)**2-p*p)*fp(r)
    n=q.shape[1]
    return np.sum(te,axis=(1,2,3))/math.sqrt(n**3)

def ham(q,p):return potential(q)+.5*np.sum(p*p,axis=(1,2,3))

def hmc_step(q,step=.040,L=17):
    v0=rng.normal(0,math.sqrt(T),size=q.shape)
    h0=potential(q)+.5*np.sum(v0*v0,axis=(1,2,3))
    qt=q.copy();vt=v0.copy()
    vt-=.5*step*gradU(qt)
    for z in range(L):
        qt+=step*vt
        if z<L-1:vt-=step*gradU(qt)
    vt-=.5*step*gradU(qt)
    h1=potential(qt)+.5*np.sum(vt*vt,axis=(1,2,3))
    accepted=np.log(rng.uniform(size=q.shape[0]))<-(h1-h0)/T
    return np.where(accepted[:,None,None,None],qt,q),float(np.mean(accepted))

def standard_error(z):
    return float(np.std(z,ddof=1)/math.sqrt(len(z)))

def sim(n,chains=160,hmc_burn=350,dt=.02,max_time=24.,interval=10):
    q=rng.normal(0,.40,size=(chains,n,n,n))
    q[:chains//2]=0.
    accepted=[]
    for it in range(hmc_burn):
        q,acc=hmc_step(q)
        accepted.append(acc)
    b=gradU(q)
    ratio=(np.sum(q*b,axis=(1,2,3))/(n**3*T))
    p=rng.normal(0,math.sqrt(T),size=q.shape)
    E0=ham(q,p)
    j0=total_current(q,p)
    lj0=lj_current(q,p)
    n_steps=round(max_time/dt)
    assert abs(n_steps*dt-max_time)<1e-9
    times=[];joint=[];forcejoint=[];j2=[]
    integral=np.zeros(chains)
    jprev=j0
    energy_max_abs=0.
    for step in range(n_steps+1):
        if step%interval==0:
            times.append(step*dt)
            j=total_current(q,p)
            lj=lj_current(q,p)
            joint.append(j*j0)
            forcejoint.append(lj*lj0)
            j2.append(j*j)
        if step==n_steps:break
        # velocity Verlet: unchanged original Hamiltonian flow discretized symplectically
        p_half=p-.5*dt*gradU(q)
        q=q+dt*p_half
        p=p_half-.5*dt*gradU(q)
        jnext=total_current(q,p)
        integral+=dt*(jprev+jnext)*.5
        jprev=jnext
        if (step+1)%100==0:
            energy_max_abs=max(energy_max_abs,float(np.max(np.abs(ham(q,p)-E0))))
    times=np.array(times)
    joint=np.array(joint)
    forcejoint=np.array(forcejoint)
    j2=np.array(j2)
    assert len(times)==len(joint)==len(forcejoint)
    m=float(np.mean(joint[0]))
    m2=float(np.mean(forcejoint[0]))
    # each chain contributes one finite-time Abel estimator; report conventional SE
    theta=[]
    for eta in (.25,.5,1.):
        weight=np.exp(-eta*times)
        K_per_chain=np.trapezoid(weight[:,None]*joint,times,axis=0)
        force_per_chain=np.trapezoid(weight[:,None]*forcejoint,times,axis=0)
        defect_per_chain=(eta*joint[0]-force_per_chain-eta**2*K_per_chain)
        theta.append({
            'eta':eta, 'K_truncated_mean':float(np.mean(K_per_chain)),
            'K_truncated_sem':standard_error(K_per_chain),
            'force_abel_truncated_mean':float(np.mean(force_per_chain)),
            'ledger_residual_truncated_mean':float(np.mean(defect_per_chain)),
            'ledger_residual_truncated_sem':standard_error(defect_per_chain),
            'generic_current_tail_bound':m*math.exp(-eta*max_time)/eta,
            'generic_force_tail_bound':m2*math.exp(-eta*max_time)/eta,
            'warning':'No certified Gibbs-sampling accuracy; residual also includes quadrature error.'
        })
    # Helfand w(t)=int_0^t j(s)ds, at last time t; strictly nonnegative per trajectory
    hper=integral*integral/max_time
    return {'N':n,'V':n**3,'chains':chains,'hmc_burn_moves':hmc_burn,
         'hmc_acceptance_avg_last_200':float(np.mean(accepted[-200:])),
         'config_virial_E_qgradU_over_VT':float(np.mean(ratio)),
         'config_virial_sem':standard_error(ratio),
         'config_virial_halves':[float(np.mean(ratio[:chains//2])),float(np.mean(ratio[chains//2:]))],
         'tmax':max_time,'dt':dt,'record_interval':dt*interval,
         'max_abs_energy_drift':energy_max_abs,
         'max_relative_energy_drift':energy_max_abs/float(np.mean(E0)),
         'current_variance_initial':m,'current_var_sem':standard_error(joint[0]),
         'current_variance_last':float(np.mean(j2[-1])),
         'force_variance_initial':m2,
         'Cj_time_samples':{str(t):float(np.mean(joint[round(t/(dt*interval))])) for t in (0,1,2,4,8,16,24)},
         'helfand_at_tmax':float(np.mean(hper)),
         'helfand_sem':standard_error(hper),
         'abel_and_force':theta}

out={'version':'V169','model':'original pinned quartic 3D',
     'gibbs_sample_method':'independent-chain finite-burn HMC for initial q only; exact Gaussian p',
     'physical_flow_method':'deterministic velocity Verlet, without stochastic collisions',
     'seed':SEED,'parameters':{'nu_squared':NU2,'omega_squared':OM2,'quartic_g':G,'T':T},
     'diagnostic_scope':'finite-volume exploratory; no rigorous error control for HMC thermalization or infinite limits',
     'status':'NOT_CLOSED: fixed-g DC and N2 nonlinear Fourier',
     'runs':[]}
for n in (3,4):
    print('running N',n,flush=True)
    v=sim(n,chains=72,hmc_burn=100,dt=.04,max_time=24.,interval=5)
    print('  N',n,'m',v['current_variance_initial'],'H',v['helfand_at_tmax'],
          'drift',v['max_relative_energy_drift'],'HMC accept',v['hmc_acceptance_avg_last_200'],flush=True)
    out['runs'].append(v)
    Path(__file__).with_name('V169_TRUE_FLOW_DIAGNOSTICS.json').write_text(json.dumps(out,indent=2)+'\n')
Path(__file__).with_name('V169_TRUE_FLOW_DIAGNOSTICS.json').write_text(json.dumps(out,indent=2)+'\n')
print('saved V169_TRUE_FLOW_DIAGNOSTICS.json')
