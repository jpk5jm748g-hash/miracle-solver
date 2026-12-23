#!/usr/bin/env python3
"""R4: independent optical-curvature audit, finite-time coherent dephasing,
and pump threshold maps for the 4-site Hubbard ring.

Units hbar=t_h=1. All identities are finite-dimensional exact statements;
reported numerical residuals are floating-point estimates, not interval proofs.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, eigvalsh, norm, svd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r2 as R2
import verify_r3 as R3
import verify_mott as R1


def energy_shells(vals,tol=2e-8):
    bounds=[0]
    bounds += [j for j in range(1,len(vals)) if vals[j]-vals[j-1]>tol]
    bounds += [len(vals)]
    return [slice(bounds[i],bounds[i+1]) for i in range(len(bounds)-1)]


def curvature_analytic(m, psi):
    """Independent Schrieffer-Wolff/Kato block-resolvent expression."""
    ev,V=eigh(m['H0']);c=V.conj().T@psi
    S=energy_shells(ev);J=V.conj().T@(-R2.Ha(m,0.0))@V
    K=V.conj().T@(-m['hc'])@V
    total=0.0;terms=[]
    for sl in S:
        i=np.arange(sl.start,sl.stop);other=np.r_[np.arange(sl.start),np.arange(sl.stop,len(ev))]
        coeff=c[i];value=float(np.vdot(coeff,K[np.ix_(i,i)]@coeff).real)
        if len(other):
            denom=ev[i[0]]-ev[other]
            # J_{i,n} J_{n,j} / (E - E_n)
            L=J[np.ix_(i,other)]
            corr=(L/denom[None,:])@L.conj().T
            value+=2*float(np.vdot(coeff,corr@coeff).real)
        total+=value
        terms.append({'energy':float(ev[i[0]]),'degeneracy':len(i),'mass':float(norm(coeff)**2), 'weighted_curvature':value})
    return float(total),terms


def curvature_kato_finite(m,psi,hs=(.02,.01,.005)):
    """Independent flux finite differences, using polar transport of each
    degenerate eigenprojector (not arbitrarily matched eigenvectors)."""
    ev,V=eigh(m['H0']);c=V.conj().T@psi;S=energy_shells(ev)
    result=[]
    for h in hs:
        cum=0.0
        for sh in S:
            V0=V[:,sh];c0=c[sh];e0=float(ev[sh.start]);q=[]
            for sign in (1,-1):
                vf,VA=eigh(R2.H(m,sign*h))
                Vh=VA[:,sh]
                overlap=Vh.conj().T@V0
                uu,sv,wh=svd(overlap)
                assert min(sv)>.9, ('shell overlap too small',e0,min(sv))
                polar=uu@wh
                heff=polar.conj().T@np.diag(vf[sh])@polar
                q.append(heff)
            curv=(q[0]+q[1]-2*e0*np.eye(len(c0)))/(h*h)
            cum+=float(np.vdot(c0,curv@c0).real)
        result.append({'h':h,'kato_flux_finite_curvature':float(cum)})
    return result


def coherent_time_average(m,psi,times=(10.,50.,200.,1000.)):
    """Exact spectral sinc average, exact trace-norm residual and proven
    triangle bound for finite-time Cesaro average versus energy-pinching."""
    E,V=eigh(m['H0']);c=V.conj().T@psi;S=energy_shells(E)
    blocks=np.zeros((len(E),len(E)),dtype=complex)
    for s in S:
        blocks[s,s]=np.outer(c[s],c[s].conj())
    gaps=E[:,None]-E[None,:]
    raw=np.outer(c,c.conj())
    k=V.conj().T@(-m['hc'])@V
    pinched_K=float(np.trace(k@blocks).real)
    results=[]
    for T in times:
        f=np.exp(-.5j*gaps*T)*np.sinc(gaps*T/(2*np.pi))
        avg=raw*f
        resid=(avg-blocks);resid=.5*(resid+resid.conj().T)
        error=float(np.sum(np.abs(eigvalsh(resid))))
        bnd=0.
        for ia,s in enumerate(S):
            for jb,r in enumerate(S):
                if ia==jb:continue
                gap=abs(float(E[s.start]-E[r.start]))
                bnd+=min(1.,2/(T*gap))*norm(c[s])*norm(c[r])
        Kmean=float(np.trace(k@avg).real)
        results.append({'averaging_T':T,'trace_distance_norm1':error,'analytical_upper_bound':float(bnd),
                        'mean_K':Kmean,'pinched_K':pinched_K,'K_difference':Kmean-pinched_K})
    assert all(row['trace_distance_norm1']<=row['analytical_upper_bound']+1e-10 for row in results)
    return results


def instant_efield_impulse(m,psi,epslist=(.02,.01,.005,.0025)):
    """An electric delta pulse E(t)=eps delta(t-t0) corresponds to A=-eps
    for later times. The immediate probe-current derivative is K=<H''>."""
    K=R3.eexp(psi,-m['hc'])
    cur=[]
    for e in epslist:
        Jp=R3.eexp(psi,-R2.Ha(m,-e))
        Jm=R3.eexp(psi,-R2.Ha(m,+e))
        deriv=float((Jp-Jm)/(2*e))
        cur.append({'epsilon':e,'instantaneous_dJ_dEimpulse':deriv,'K_exact':K,
                    'difference':deriv-K,'expected_sinc_difference':K*(np.sin(e)/e-1)})
    return cur


def map_pulses(m, omega, out):
    """Finite-matrix scan, no bulk phase boundary. Includes numerical work
    integration in each solve and checks gauge work identity."""
    e,V=eigh(m['H0']);g=V[:,0]
    amps=[.12,.24,.36,.48,.60,.72]
    taus=[.55,.85,1.1]
    ratios=[.7,.85,1.,1.15,1.3]
    records=[]
    for tau in taus:
        for ratio in ratios:
            om=omega*ratio
            for amp in amps:
                t0=-8*tau;t1=-t0
                a0=R1.pulse(t0,amp,tau,om)[0]
                a1=R1.pulse(t1,amp,tau,om)[0]
                ein=R3.eexp(g,R2.H(m,a0))
                def rhs(t,y):
                    A,Ad=R1.pulse(t,amp,tau,om)
                    v=y[:-1]
                    return np.r_[-1j*R2.H(m,A)@v,complex(R3.eexp(v,R2.Ha(m,A))*Ad)]
                sol=solve_ivp(rhs,(t0,t1),np.r_[g,[0j]],method='DOP853',rtol=3e-10,atol=1e-11)
                if not sol.success:raise RuntimeError(sol.message)
                vf=sol.y[:-1,-1]
                work=float(sol.y[-1,-1].real)
                delta=R3.eexp(vf,R2.H(m,a1))-ein
                D=R3.eexp(vf,m['D'])
                S=R3.eexp(vf,m['S'])
                N=R3.eexp(vf,m['N'])
                records.append({'amp':amp,'tau':tau,'omega_ratio':ratio,'omega':om,'absorbed_work':work,
                                'energy_delta':delta,'energy_residual':delta-work,'doublon':D,
                                'S_pi':S,'N_pi':N,'norm_residual':abs(float(np.vdot(vf,vf).real)-1)})
    assert max(abs(r['energy_residual']) for r in records)<3e-7
    assert max(r['norm_residual'] for r in records)<3e-7
    with (out/'r4_scan.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    return records


def threshold_roots(m, omega, scan, out, criterion=.20):
    """Approximate finite-system roots of D_final(A,tau,omega)=0.20.
    Brackets come from sampled grid and are not interval-certified."""
    val,V=eigh(m['H0']); g=V[:,0]
    taus=sorted(set(r['tau'] for r in scan)); answers=[]
    for tau in taus:
        subset=sorted([r for r in scan if r['tau']==tau and r['omega_ratio']==1.0],key=lambda r:r['amp'])
        def fun(amp):
            t0,t1=-8*tau,8*tau
            def rhs(t,y):return -1j*R2.H(m,R1.pulse(t,amp,tau,omega)[0])@y
            sol=solve_ivp(rhs,(t0,t1),g,method='DOP853',rtol=2e-11,atol=7e-13)
            if not sol.success:raise RuntimeError(sol.message)
            return R3.eexp(sol.y[:,-1],m['D'])-criterion
        for lower,upper in zip(subset[:-1],subset[1:]):
            fa=float(lower['doublon']-criterion);fb=float(upper['doublon']-criterion)
            if fa*fb<0:
                root=brentq(fun,float(lower['amp']),float(upper['amp']),xtol=1e-11,rtol=1e-11)
                answers.append({'tau':tau,'omega_ratio':1.0,'criterion_doublon':criterion,
                                'root_amplitude':float(root),'root_residual':float(fun(root)),
                                'bracket_low':float(lower['amp']),'bracket_high':float(upper['amp'])})
    with (out/'r4_threshold_roots.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(answers[0]));w.writeheader();w.writerows(answers)
    assert max(abs(x['root_residual']) for x in answers)<1e-8
    return answers


def plot_r4(out,scan,dephase,kato,exactD,inst):
    tauvals=sorted(set(r['tau'] for r in scan));freq=sorted(set(r['omega_ratio'] for r in scan));amps=sorted(set(r['amp'] for r in scan))
    fig,ax=plt.subplots(1,3,figsize=(11.6,3.6),sharex=True,sharey=True)
    for k,tau in enumerate(tauvals):
        vals=np.array([[next(r['doublon'] for r in scan if r['tau']==tau and r['omega_ratio']==fq and r['amp']==a) for a in amps] for fq in freq])
        im=ax[k].imshow(vals,origin='lower',aspect='auto',cmap='viridis',extent=[amps[0],amps[-1],freq[0],freq[-1]],vmin=0,vmax=.5)
        ax[k].set(title=f'Pump width tau={tau}',xlabel='Peierls amplitude A0')
    ax[0].set_ylabel('Carrier frequency / first allowed transition')
    fig.colorbar(im,ax=ax.ravel().tolist(),label='Final doublon per site',shrink=.82)
    fig.subplots_adjust(right=.91,left=.065,bottom=.18,top=.88,wspace=.09)
    fig.savefig(out/'figure8_pump_parameter_scan.png',dpi=170);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(10,3.5))
    ax[0].loglog([r['averaging_T'] for r in dephase],[r['trace_distance_norm1'] for r in dephase],'-o',label='Exact trace-norm distance')
    ax[0].loglog([r['averaging_T'] for r in dephase],[r['analytical_upper_bound'] for r in dephase],'--s',label='Proven triangle upper bound')
    ax[0].set(xlabel='Cesaro averaging time T (1/t_h)',ylabel='Trace norm',title='Coherent to energy-pinched time average')
    ax[0].legend(fontsize=7)
    ax[1].plot([r['h']**2 for r in kato],[r['kato_flux_finite_curvature'] for r in kato],'o-',label='Flux curvature via Kato transport')
    ax[1].axhline(exactD,ls='--',c='black',label='Spectral block resolvent')
    ax[1].set(xlabel='Flux step h squared',ylabel='Weighted effective curvature',title='Independent optical-weight identity')
    ax[1].legend(fontsize=7)
    fig.tight_layout();fig.savefig(out/'figure9_dephasing_curvature.png',dpi=170);plt.close(fig)


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('results'))
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    m=R2.ring_mats();vals,V=eigh(m['H0']);g=V[:,0]
    J=-R2.Ha(m,0);w=np.abs(V.conj().T@J@g)**2
    omega=min(float(vals[j]-vals[0]) for j in range(1,len(vals)) if w[j]>1e-9 and vals[j]-vals[0]>1e-9)
    amp=.42;tau=.85
    g,psi=R3.ring_final_state(m,amp,tau,omega)
    ground=R3.stationary_spectral_data(m,g)
    pinched=R3.stationary_spectral_data(m,psi)
    Ds,contributions=curvature_analytic(m,psi)
    Dg,_=curvature_analytic(m,g)
    finite=curvature_kato_finite(m,psi)
    timeavg=coherent_time_average(m,psi)
    instantaneous=instant_efield_impulse(m,psi)
    scan=map_pulses(m,omega,a.out)
    roots=threshold_roots(m,omega,scan,a.out)
    # Independent tests are not merely K+2*sum arithmetic rearrangements.
    assert abs(Ds-pinched['D'])<2e-11
    assert abs(Dg-ground['D'])<2e-11
    assert abs(finite[-1]['kato_flux_finite_curvature']-Ds)<3e-3
    assert abs(instantaneous[-1]['difference'])<1e-4
    assert abs(instantaneous[-1]['difference']-instantaneous[-1]['expected_sinc_difference'])<1e-10
    plot_r4(a.out,scan,timeavg,finite,Ds,instantaneous)
    result={'ring':{'L':4,'N_up':2,'N_down':2,'U':8,'Hilbert_dimension':36,
                    'amp':amp,'tau':tau,'pump_omega':omega},
            'independent_optical_audit':{
                'stationary_pinched_D':pinched['D'],'effective_block_curvature':Ds,
                'difference':Ds-pinched['D'],'ground_D':ground['D'],
                'ground_effective_curvature':Dg,
                'kato_projector_flux_curvature':finite,
                'shell_contributions':contributions},
            'coherence_dephasing':timeavg,
            'instantaneous_electric_impulse':instantaneous,
            'operational_threshold_roots':roots,
            'parameter_scan':{'rows':len(scan),'amplitudes':sorted(set(r['amp'] for r in scan)),
                              'tau':sorted(set(r['tau'] for r in scan)),
                              'frequency_ratios':sorted(set(r['omega_ratio'] for r in scan)),
                              'max_work_residual':max(abs(r['energy_residual']) for r in scan),
                              'max_norm_residual':max(r['norm_residual'] for r in scan),
                              'max_doublon':max(r['doublon'] for r in scan),
                              'min_doublon':min(r['doublon'] for r in scan),
                              'max_absorbed_work':max(r['absorbed_work'] for r in scan),
                              'min_absorbed_work':min(r['absorbed_work'] for r in scan),
                              'peak_doublon_params':max(scan,key=lambda r:r['doublon']),
                              'peak_absorption_params':max(scan,key=lambda r:r['absorbed_work'])},
            'theoretical_scope':'Finite exact spectral identities; numerical checks not certified intervals. No bulk phase boundary.',
            'all_assertions_passed':True}
    (a.out/'r4_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    (a.out/'r4_run_log.txt').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'all_assertions_passed':True,'curvature':{'spectral_D':pinched['D'],'analytic':Ds,'finite':finite},
                      'dephasing':timeavg,'impulse':instantaneous,'roots':roots,'scan':result['parameter_scan']},indent=2))
if __name__=='__main__':main()
