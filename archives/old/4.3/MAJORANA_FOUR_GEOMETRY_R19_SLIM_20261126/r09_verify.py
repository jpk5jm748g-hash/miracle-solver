#!/usr/bin/env python3
"""R09: finite spinful parent-BdG/Dirichlet-Poisson gate fixed point.
All inputs synthetic, frozen BCS parent pairing (not a 3D semiconductor computation).
Uses only standard finite-dimensional BdG, finite-temperature occupations,
Dirichlet graph Poisson Green matrices, and standard scattering theory.
"""
import json
import time
from pathlib import Path
from dataclasses import asdict
import numpy as np
from scipy.linalg import eigh, solve
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r08_verify import Params,Device,transport,majorana_phs,schur

HERE=Path(__file__).resolve().parent

def poisson_kernel(N,M,strength=0.42,onsite=5.0):
    ns=N*M
    A=np.zeros((ns,ns))
    for j in range(N):
        for m in range(M):
            k=j*M+m
            for jj,mm in [(j-1,m),(j+1,m),(j,m-1),(j,m+1)]:
                if 0<=jj<N and 0<=mm<M:A[k,jj*M+mm]=1
    L=onsite*np.eye(ns)-A
    ev=np.linalg.eigvalsh(L)
    assert ev[0]>0
    K=strength*solve(L,np.eye(ns),assume_a='pos')
    assert np.linalg.eigvalsh(K)[0]>0
    return K,ev

def wire_site_idxs(d):
    return np.array([[d.idx(0,j,m,s) for s in range(2)]
                     for j in range(d.p.N) for m in range(d.p.M)],int)

def gated_bdg(H0, d, v):
    out=H0.copy(); ii=wire_site_idxs(d).ravel()
    vv=np.repeat(np.asarray(v),2)
    out[ii,ii]+=vv
    out[ii+d.ne,ii+d.ne]-=vv
    return out

def density(H,d):
    eig,u=eigh(H,check_finite=False)
    f=expit(-d.p.beta*eig)
    occ=np.sum(np.abs(u[:d.ne,:])**2*f[None,:],axis=1)
    return occ[wire_site_idxs(d)].sum(axis=1)

def poisson_iter(d, amp, gate, K, mix=0.42, tol=2e-10, maxit=150):
    H0=d.bdg(amp)
    ref=np.ones(d.p.N*d.p.M)
    v=gate.copy(); errors=[]
    for itr in range(maxit):
        n=density(gated_bdg(H0,d,v),d)
        target=gate+K@(n-ref)
        r=float(np.max(np.abs(v-target)))
        errors.append(r)
        if r<tol: break
        v=v+mix*(target-v)
    H=gated_bdg(H0,d,v)
    n=density(H,d)
    residual=float(np.max(np.abs(v-gate-K@(n-ref))))
    return H,v,n,dict(iterations=itr+1,residual=residual,converged=residual<tol,
                      history=errors,charge_sum=float(n.sum()),max_screening=float(np.max(np.abs(v-gate))))

def joint_phase_constrained_bcs_poisson(d, K, gate, beta_pair_mix=0.4, v_mix=0.42, tol=4e-9, maxit=140):
    """Numerical coupled Hartree + parent BCS amplitude iteration.
    The superconducting island phases remain EXTERNALLY BIASED (not varied);
    imaginary anomalous residuals represent imposed current sources.
    Only a finite numerical residual, not a theorem of uniqueness/minimality.
    """
    p=d.p
    v=gate.copy()
    amp=np.full((p.N,p.M),1.058)
    residuals=[]
    for step in range(maxit):
        H=gated_bdg(d.bdg(amp),d,v)
        n=density(H,d)
        target_a,im=d.update(H)
        target_v=gate+K@(n-1.)
        err_v=float(np.max(np.abs(v-target_v)))
        err_a=float(np.max(np.abs(amp-target_a)))
        residuals.append(max(err_v,err_a))
        if max(err_v,err_a)<tol:break
        amp=amp+beta_pair_mix*(target_a-amp)
        v=v+v_mix*(target_v-v)
    H=gated_bdg(d.bdg(amp),d,v)
    n=density(H,d)
    target_a,im=d.update(H)
    res_v=float(np.max(np.abs(v-gate-K@(n-1.))))
    res_a=float(np.max(np.abs(amp-target_a)))
    result={'iterations':step+1,'hartree_residual':res_v,'amplitude_residual':res_a,
            'phase_constraint_imaginary_anomalous_residual':float(im),
            'amp_min':float(amp.min()),'amp_max':float(amp.max()),
            'converged':bool(max(res_v,res_a)<tol),'residual_history':residuals,
            'mean_screening_shift':float(np.mean(v-gate)),'max_screening_shift':float(np.max(np.abs(v-gate)))}
    assert result['converged']
    return H,v,n,amp,result

def test_monotonicity(d,amp,K,gate,ntrials=24):
    H0=d.bdg(amp); rng=np.random.default_rng(988)
    worst=-float('inf');pairs=[]
    for _ in range(ntrials):
        v=gate+rng.normal(0,0.10,len(gate));w=gate+rng.normal(0,0.10,len(gate))
        nn=density(gated_bdg(H0,d,v),d);mm=density(gated_bdg(H0,d,w),d)
        q=float(np.dot(v-w,nn-mm))
        worst=max(worst,q);pairs.append(q)
        assert q<=1e-10,q
    return {'sample_count':ntrials,'largest_monotonicity_quadratic':worst,'all_nonpositive':True}

def static_transport(H,d):
    S,r,W=transport(H,d,energy=0.0,gamma=0.08)
    assert r['S_unitarity_norm']<1e-10
    assert majorana_phs(H)<1e-10
    sch=schur(H,d,0.06,W)
    assert sch['full_reduced_S_residual']<1e-10
    return r,sch

def gauge_covariance(H,d,energy=0.051):
    """Exact Nambu U(1) local gauge covariance for full parent+wire matrix."""
    rng=np.random.default_rng(19)
    chi=rng.uniform(-0.8,0.8,d.ne)
    U=np.diag(np.r_[np.exp(1j*chi),np.exp(-1j*chi)])
    transformed=U@H@U.conj().T
    H2=H.copy(); H2[:d.ne,:d.ne]*=np.exp(1j*(chi[:,None]-chi[None,:]))
    H2[:d.ne,d.ne:]*=np.exp(1j*(chi[:,None]+chi[None,:]))
    H2[d.ne:,:d.ne]*=np.exp(-1j*(chi[:,None]+chi[None,:]))
    H2[d.ne:,d.ne:]*=np.exp(-1j*(chi[:,None]-chi[None,:]))
    r=float(np.linalg.norm(H2-transformed,ord='fro'))
    assert r<1e-11
    # If normal-lead contact modes are changed with the gauge, S is unchanged.
    _,_,W=transport(H,d,energy=energy)
    W2=U@W
    WW=W@W.conj().T
    def scat(A,Z):
        return np.eye(Z.shape[1])-2j*Z.conj().T@solve(energy*np.eye(len(A))-A+1j*Z@Z.conj().T,Z,check_finite=False)
    rs=float(np.linalg.norm(scat(H,W)-scat(transformed,W2),2))
    assert rs<2e-11
    return {'BdG_covariance_residual':r,'scattering_covariance_residual':rs}

def solve_with_gate(d,amp,K,gate):
    H,v,n,diag=poisson_iter(d,amp,gate,K)
    t,s=static_transport(H,d)
    return H,v,n,diag,t,s

def apply_seam_orbital_phase(d, phase):
    """Concentrate Peierls holonomy at the azimuthal seam for both sectors.
    This is a synthetic fixed-flux BdG Hamiltonian; no measured B-to-flux map,
    Maxwell self-field, vortices or parent critical field are supplied.
    """
    assert d.seam>0
    for r in range(2):
        for m in range(d.p.M):
            for mp in range(d.p.M):
                if abs(d.P[m,mp])<0.5:continue
                a=[d.idx(r,d.p.N-1,m,s) for s in range(2)]
                b=[d.idx(r,0,mp,s) for s in range(2)]
                original=d.h[np.ix_(a,b)].copy()
                d.h[np.ix_(a,b)]=original*np.exp(1j*phase)
                d.h[np.ix_(b,a)]=d.h[np.ix_(a,b)].conj().T
    assert np.max(abs(d.h-d.h.conj().T))<1e-12

def main():
    tic=time.time()
    p=Params()
    amp=np.full((p.N,p.M),1.058)
    K,Lspec=poisson_kernel(p.N,p.M)
    gate=np.array([0.055*np.cos(2*np.pi*j/p.N)+0.017*(m-1)+0.012*(j==0) for j in range(p.N) for m in range(p.M)])
    data={'model':'Frozen-parent-pairing 192x192 BdG + 24-site Dirichlet graph Poisson Hartree gate',
          'caveats':['Synthetic model parameters.','BCS pairing frozen at 1.058; joint BCS-Poisson fixed point not claimed.',
                     'No atomistic bandstructure, orbital depairing calibration, or measured device.'],
          'model_params':asdict(p),'poisson_strength':0.42,'poisson_onsite':5.,
          'poisson_lambda_min':float(Lspec.min()),'poisson_lambda_max':float(Lspec.max()),
          'K_min_eig':float(np.linalg.eigvalsh(K).min()),'K_max_eig':float(np.linalg.eigvalsh(K).max()),
          'K_condition':float(np.linalg.cond(K)),
          'gate':gate.tolist(),'frozen_parent_pairing':1.058,'devices':{}}
    for name,config in [('open',{'seam':0.0,'exchange':False}),
                        ('ordinary',{'seam':0.42,'exchange':False}),
                        ('exchange',{'seam':0.42,'exchange':True})]:
        d=Device(p,**config)
        H,v,n,diag,t,s=solve_with_gate(d,amp,K,gate)
        Hbare=d.bdg(amp)
        base_t,base_s=static_transport(Hbare,d)
        levels=np.linalg.eigvalsh(H)
        minor=float(np.min(levels[levels>1e-9]))
        maxgate=float(np.max(np.abs(v)))
        Hj,vj,nj,aj,diagj=joint_phase_constrained_bcs_poisson(d,K,gate)
        jt,js=static_transport(Hj,d)
        data['devices'][name]={'joint_iteration':diagj,'joint_zero_bias':jt,'joint_schur':js,
             'joint_smallest_positive':float(np.min(np.linalg.eigvalsh(Hj)[np.linalg.eigvalsh(Hj)>1e-9])),
             'iteration':diag,'zero_bias':t,'ungated_zero_bias':base_t,
             'schur':s,'smallest_positive':minor,'screened_v':v.tolist(),
             'density':n.tolist(),'max_abs_potential':maxgate,
             'finite_H_shift_bound':maxgate,
             'smallest_positive_ungated':float(np.min(np.linalg.eigvalsh(Hbare)[np.linalg.eigvalsh(Hbare)>1e-9]))}
        assert diag['converged']
        assert np.max(np.abs(v-gate-K@(n-1)))<2e-10
        assert abs(minor-data['devices'][name]['smallest_positive_ungated'])<=maxgate+1e-9
        if name=='open':
            data['monotonicity']=test_monotonicity(d,amp,K,gate)
            data['gauge_covariance']=gauge_covariance(H,d)
            # Gate map nonexpansivity check, two genuinely distinct converged solutions.
            gate2=gate+np.array([0.003*np.sin(2*np.pi*j/p.N)+0.002*(m-1) for j in range(p.N) for m in range(p.M)])
            _,v2,_,di2=poisson_iter(d,amp,gate2,K)
            Ki=np.linalg.inv(K)
            lhs=float(np.sqrt((v-v2)@Ki@(v-v2)))
            rhs=float(np.sqrt((gate-gate2)@Ki@(gate-gate2)))
            assert lhs<=rhs+1e-9 and di2['converged']
            data['gate_nonexpansivity']={'output_distance_Kinv':lhs,'input_distance_Kinv':rhs,'ratio':lhs/rhs}
    data['orbital_flux_response']={}
    for name,config in [('ordinary',{'seam':0.42,'exchange':False}),
                        ('exchange',{'seam':0.42,'exchange':True})]:
        vals=[]
        for phi in [-0.25,0.,0.25]:
            d=Device(p,**config)
            apply_seam_orbital_phase(d,phi)
            H,v,n,a,diag=joint_phase_constrained_bcs_poisson(d,K,gate)
            scattering,_=static_transport(H,d)
            vals.append({'peierls_seam_phase':phi,
                'smallest_positive_energy':float(np.min(np.linalg.eigvalsh(H)[np.linalg.eigvalsh(H)>1e-9])),
                'G_LL':scattering['G_LL'],'G_RL':scattering['G_RL'],
                'parent_amplitude_mean':float(np.mean(a)),
                'max_gap_residual':diag['amplitude_residual'],
                'max_hartree_residual':diag['hartree_residual'],
                'phase_constraint_imaginary_residual':diag['phase_constraint_imaginary_anomalous_residual']})
        data['orbital_flux_response'][name]=vals
    # Simple local trap: hard to distinguish bound level from topology by one contact.
    # Existing r08_verify includes a rigorous isolated-dot zero example; preserve as R08 control.
    data['elapsed_seconds']=round(time.time()-tic,2)
    (HERE/'r09_results.json').write_text(json.dumps(data,indent=2))
    fig,axes=plt.subplots(1,2,figsize=(10.4,3.4))
    for k in ['open','ordinary','exchange']:
        x=data['devices'][k]
        axes[0].plot(np.arange(p.N*p.M),np.array(x['screened_v'])-gate,marker='.',ms=2,label=k)
        axes[1].semilogy(x['iteration']['history'],label=k)
    axes[0].set(xlabel='Wire site index (8 x 3)',ylabel='Hartree screening shift / t',title='Finite BdG-Poisson screening')
    axes[1].set(xlabel='Fixed-point iteration',ylabel='Infinity norm residual / t',title='Self-consistency convergence')
    for ax in axes:ax.grid(alpha=.3);ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(HERE/'figures/r09_screening_convergence.pdf',bbox_inches='tight')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.1,3.1))
    for name,vv in data['orbital_flux_response'].items():
        ph=np.array([z['peierls_seam_phase'] for z in vv])
        yy=np.array([z['G_LL'] for z in vv])
        ax.plot(ph,yy,marker='o',label=name)
    ax.set(xlabel='Electronic Peierls seam phase (radians)',
           ylabel='Local zero-bias conductance (e^2/h)',
           title='Phase-constrained BdG-BCS-Poisson orbital response')
    ax.grid(alpha=.3);ax.legend()
    fig.tight_layout();fig.savefig(HERE/'figures/r09_flux_response.pdf',bbox_inches='tight');plt.close(fig)
    print(json.dumps({'all_pass':True,'time_s':data['elapsed_seconds'],
      'cases':{k:{'iterations':v['iteration']['iterations'],'residual':v['iteration']['residual'],
          'G_LL':v['zero_bias']['G_LL'],'E1':v['smallest_positive'],'max_screening':v['iteration']['max_screening']}
                  for k,v in data['devices'].items()},
        'gate_nonexpansivity':data['gate_nonexpansivity'],'monotonicity':data['monotonicity']},indent=2))

if __name__=='__main__':main()
