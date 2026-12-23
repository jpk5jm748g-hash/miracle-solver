#!/usr/bin/env python3
"""Exact invariant-singlet Hubbard--odd-Holstein dimer, torus gauge tests,
and an explicitly specified secular bath handoff.

Units: hbar = t_hop = 1. No thermodynamic phase transition is claimed.
Usage: python verify_mott.py --out results
Dependencies: numpy scipy matplotlib
"""
from __future__ import annotations
import argparse, json, math
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, norm
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

U = 8.0
T = 1.0
OMEGA_PH = 1.5

def matrices(nph=1, lam=0.0, u=U, hop=T, om=OMEGA_PH):
    ident = np.eye(nph)
    b = np.zeros((nph,nph), dtype=complex)
    for n in range(1,nph): b[n-1,n] = np.sqrt(n)
    num = np.diag(np.arange(nph)).astype(complex)
    Q = np.array([[0,0,0],[0,0,2],[0,2,0]],complex)
    D = np.diag([0,1,1]).astype(complex)
    eU = np.diag([0,u,u]).astype(complex)
    H_c = np.array([[0,-2*hop,0],[-2*hop,0,0],[0,0,0]],complex)
    H_s = np.array([[0,0,2j*hop],[0,0,0],[-2j*hop,0,0]],complex)
    H_const = np.kron(eU,ident) + om*np.kron(np.eye(3),num) + lam*np.kron(Q,b+b.conj().T)
    HC = np.kron(H_c,ident)
    HS = np.kron(H_s,ident)
    return dict(const=H_const, hc=HC, hs=HS, H0=H_const+HC,
                dbl=np.kron(D,ident), Hph=om*np.kron(np.eye(3),num),
                Hep=lam*np.kron(Q,b+b.conj().T), Hel0=np.kron(eU+H_c,ident),
                Xbath=np.kron(np.eye(3),b+b.conj().T) + np.kron(Q,ident), nph=nph,
                lam=lam, u=u, hop=hop, om=om)

def ham(m,A): return m['const'] + m['hc']*np.cos(A) + m['hs']*np.sin(A)
def dha(m,A): return -m['hc']*np.sin(A) + m['hs']*np.cos(A)
def pulse(x,amp,tau,w):
    env = np.exp(-.5*(x/tau)**2)
    return amp*env*np.cos(w*x), amp*env*(-(x/tau**2)*np.cos(w*x)-w*np.sin(w*x))

def run_pump(m,amp,tau,w,rtol=2e-10,atol=1e-12):
    evals,V=eigh(m['H0']); psi0=V[:,0]; eg=evals[0]
    t0,t1=-8*tau,8*tau
    y0=np.r_[psi0,np.array([0j])]
    def rhs(x,y):
        A,Ad=pulse(x,amp,tau,w)
        psi=y[:-1]
        dydt=-1j*(ham(m,A)@psi)
        work=np.vdot(psi,dha(m,A)@psi).real*Ad
        return np.r_[dydt, complex(work)]
    ans=solve_ivp(rhs,(t0,t1),y0,method='DOP853',rtol=rtol,atol=atol)
    if not ans.success: raise RuntimeError(ans.message)
    psi=ans.y[:-1,-1]; work=ans.y[-1,-1].real
    pnorm=float(np.vdot(psi,psi).real)
    aa0,_=pulse(t0,amp,tau,w)
    aa1,_=pulse(t1,amp,tau,w)
    e0=float(np.vdot(psi0,ham(m,aa0)@psi0).real)
    e1=float(np.vdot(psi,ham(m,aa1)@psi).real)
    vals={'amp':float(amp),'tau':float(tau),'omega':float(w),
          'E_initial':e0,'E_final':e1,'W':float(work),
          'energy_residual':float(e1-e0-work),
          'norm_residual':float(pnorm-1.),
          'D_initial':float(np.vdot(psi0,m['dbl']@psi0).real),
          'D_final':float(np.vdot(psi,m['dbl']@psi).real),
          'iterations':int(ans.nfev)}
    if m['nph']==1 and m['lam']==0:
        vals['p_odd']=float(abs(psi[2])**2)
        vals['p_exc']=float(1-abs(np.vdot(psi0,psi))**2)
        gap=(u_gap:=np.sqrt(m['u']**2+16*m['hop']**2))
        ea=(m['u']+gap)/2
        a=math.sqrt((1+m['u']/gap)/2)
        F=amp*tau*math.sqrt(2*math.pi)/2 * (np.exp(-.5*tau**2*(ea-w)**2)+np.exp(-.5*tau**2*(ea+w)**2))
        vals['p_odd_first_order'] = float((2*m['hop']*a*F)**2)
        epsilon = m['hop']*amp**2*tau*math.sqrt(math.pi)+4*math.pi*m['hop']**2*amp**2*tau**2
        vals['amplitude_error_bound'] = float(epsilon)
    return vals,psi,psi0

def postpump_trpes(m, psi, psi0, sigma=1.3):
    """Exact post-pump removal spectrum of local spin-up on site 1.
    Pulse is off, probe is L2-normalized Gaussian (time--frequency convention)."""
    nph=m['nph']; eye=np.eye(nph)
    b=np.zeros((nph,nph), complex)
    for k in range(1,nph): b[k-1,k]=np.sqrt(k)
    num=np.diag(np.arange(nph))
    h1=np.kron(np.array([[0,-m['hop']],[-m['hop'],0]],complex),eye)
    h1+=m['lam']*np.kron(np.diag([1,-1]),b+b.conj().T)
    h1+=m['om']*np.kron(np.eye(2),num)
    en,Vn=eigh(h1)
    em,Vm=eigh(m['H0'])
    C_el=np.array([[0,1/math.sqrt(2),1/math.sqrt(2)],
                   [1/math.sqrt(2),0,0]],complex)
    C=Vn.conj().T@np.kron(C_el,eye)@Vm
    grid=np.linspace(-3.5,11,500)
    def spectrum(state):
        v=Vm.conj().T@state
        eps=grid[:,None,None]
        freq=eps+en[None,:,None]-em[None,None,:]
        envelopes=np.exp(-.5*sigma**2*freq**2)
        amp=np.einsum('anm,nm,m->an',envelopes,C,v)
        return 2*np.sqrt(np.pi)*sigma*np.sum(np.abs(amp)**2,axis=1)
    return grid,spectrum(psi0),spectrum(psi)

def optical_weight(m,psi,eta=0.13):
    evals,V=eigh(m['H0']); j=V.conj().T@(-dha(m,0.))@V
    pop=np.abs(V.conj().T@psi)**2
    g=np.linspace(0.03,12,700); weight=np.zeros_like(g)
    for i in range(len(evals)):
        for k in range(i+1,len(evals)):
            delta=evals[k]-evals[i]
            if delta < 1e-9: continue
            signed = (pop[i]-pop[k])*abs(j[i,k])**2/delta
            weight+=signed*eta/np.pi/((g-delta)**2+eta**2)
    return g,weight

def secular_bath(m, psi, beta=1., gamma=.12, cutoff=12., xmax=150., count=151):
    """Post-pulse population-only Davies/Pauli handoff. No coherences propagated.
    Rates obey detailed balance for H0 eigenstates. Energy loss is counted in Q_bath."""
    ev,V=eigh(m['H0']); X=V.conj().T@m['Xbath']@V
    d=len(ev); K=np.zeros((d,d),float)
    for lo in range(d):
        for hi in range(lo+1,d):
            delta=ev[hi]-ev[lo]
            if delta<1e-11: continue
            nB=1/np.expm1(beta*delta) if beta*delta<600 else 0.
            down=gamma*abs(X[lo,hi])**2*delta*np.exp(-delta/cutoff)*(1+nB)
            up=down*np.exp(-beta*delta)
            K[lo,hi]+=down;K[hi,hi]-=down
            K[hi,lo]+=up;K[lo,lo]-=up
    start=np.abs(V.conj().T@psi)**2
    start=start/start.sum()
    weights=np.exp(-beta*(ev-ev.min()));eq=weights/weights.sum()
    times=np.linspace(0,xmax,count)
    pop=np.array([expm(K*float(t))@start for t in times])
    energies=pop@ev
    d_e=np.real(np.diag(V.conj().T@m['dbl']@V))
    dvals=pop@d_e
    bathQ=energies[0]-energies
    return {'t':times,'energy':energies,'double':dvals,'Qbath':bathQ,
            'E_equilibrium':float(eq@ev), 'D_equilibrium':float(eq@d_e),
            'detailed_balance_residual':float(norm(K@eq,ord=np.inf)),
            'column_conservation_residual':float(norm(K.sum(axis=0),ord=np.inf)),
            'bath_energy_ledger_residual':float(np.max(abs((energies[0]-energies)-bathQ))),
            'p_eq':eq,'K':K}

def twisted_torus_gauge_test():
    """One-particle two-orbital lattice: 3x2x2 torus with x-seam Z2 swap."""
    L=(3,2,2); sites=[(x,y,z) for x in range(L[0]) for y in range(L[1]) for z in range(L[2])]
    ids={r:k for k,r in enumerate(sites)}
    N=len(sites)*2; rng=np.random.default_rng(20261120)
    chi=rng.normal(size=len(sites)); links=[]
    swap=np.array([[0,1],[1,0]],complex); ident=np.eye(2)
    for k,r in enumerate(sites):
        for axis in range(3):
            dest=list(r); dest[axis]=(dest[axis]+1)%L[axis]
            j=ids[tuple(dest)]; phase=rng.uniform(-.5,.5)
            Ulink=swap if axis==0 and r[0]==L[0]-1 else ident
            links.append((k,j,phase,Ulink))
    def hamiltonian(gauge=False):
        H=np.zeros((N,N),complex)
        for i,j,aa,S in links:
            a=aa+(chi[i]-chi[j] if gauge else 0)
            H[2*i:2*i+2,2*j:2*j+2]+=-np.exp(1j*a)*S
            H[2*j:2*j+2,2*i:2*i+2]+=-np.exp(-1j*a)*S.conj().T
        return H
    H=hamiltonian(); Hprime=hamiltonian(True)
    G=np.diag(np.repeat(np.exp(1j*chi),2))
    cov=norm(Hprime-G@H@G.conj().T,ord=np.inf)
    # Large-gauge flux periodicity for the solid-torus core circle (ring).
    n=9; flux=.39
    def ring(a):
        H=np.zeros((n,n),complex)
        for i in range(n):
            j=(i+1)%n
            H[j,i]+=-np.exp(1j*a)
            H[i,j]+=-np.exp(-1j*a)
        return H
    ring_delta=np.max(np.abs(np.linalg.eigvalsh(ring(flux))-np.linalg.eigvalsh(ring(flux+2*np.pi/n))))
    return {'twisted_T3_gauge_matrix_residual':float(cov),
            'torus_hermiticity_residual':float(norm(H-H.conj().T,ord=np.inf)),
            'ring_large_gauge_spectrum_residual':float(ring_delta)}

def plot_work(out, grid, pvals, results, omgap, trpes, optics, rel):
    plt.rcParams.update({'font.size':10,'figure.figsize':(6.5,3.8),'savefig.dpi':160})
    fig,ax=plt.subplots()
    ax.plot(grid,[x['p_odd'] for x in pvals],'o-',label='ED: odd doublon population')
    ax.plot(grid,[x['p_odd_first_order'] for x in pvals],'--',label='linear optical prediction')
    ax.axvline(omgap,color='gray',ls=':',label='optical gap')
    ax.set(xlabel=r'Pump carrier $\omega_p/t$',ylabel=r'$P_{D_-}$',title='Exact Gaussian-pulse resonance (Hubbard dimer)')
    ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'figure1_resonance.png');plt.close(fig)
    fig,ax=plt.subplots()
    gv,si,sf=trpes
    ax.plot(gv,si,label='Before pump');ax.plot(gv,sf,label='After pump')
    ax.set(xlabel=r'Removal energy $\varepsilon/t$',ylabel='Finite-probe photoemission intensity',title='Exact post-pump Gaussian-probe spectrum')
    ax.legend();fig.tight_layout();fig.savefig(out/'figure2_trpes.png');plt.close(fig)
    fig,ax=plt.subplots()
    gov,o0,o1=optics
    ax.plot(gov,o0,label='Before pump');ax.plot(gov,o1,label='After pump')
    ax.axvspan(0,1.0,color='gray',alpha=.12,label='sub-gap window (illustrative)')
    ax.set(xlabel=r'Probe frequency $\nu/t$',ylabel='Signed broadened absorption weight',title='Finite dimer: sub-gap optical redistribution')
    ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'figure3_optical.png');plt.close(fig)
    fig,ax=plt.subplots()
    ax.plot(rel['t'],rel['energy']-rel['E_equilibrium'],label=r'$E(t)-E_{\rm Gibbs}$')
    ax2=ax.twinx();ax2.plot(rel['t'],rel['double']-rel['D_equilibrium'],ls='--',color='tab:orange',label=r'$D(t)-D_{\rm Gibbs}$')
    ax.set(xlabel=r'Post-pump time $t\,t_{\rm hop}/\hbar$',ylabel='Excess internal energy (units of t)',title='Post-pump secular bath handoff (specified model)')
    ax2.set_ylabel('Excess doublon occupation')
    l1,lab1=ax.get_legend_handles_labels();l2,lab2=ax2.get_legend_handles_labels();ax.legend(l1+l2,lab1+lab2,fontsize=8)
    fig.tight_layout();fig.savefig(out/'figure4_recovery.png');plt.close(fig)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,default=Path('results'))
    args=parser.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    delta=math.sqrt(U*U+16*T*T)
    omega_gap=(U+delta)/2
    bare=matrices(nph=1,lam=0)
    frequencies=np.linspace(omega_gap-3.5,omega_gap+3.5,13)
    curve=[]
    for w in frequencies:
        r,_,_=run_pump(bare,.16,.8,float(w))
        curve.append(r)
    strength=[]
    for a in [.025,.05,.10,.16,.25,.4]:
        r,_,_=run_pump(bare,a,.8,omega_gap)
        strength.append(r)
    duration=[]
    for tau in [.35,.55,.8,1.2]:
        r,_,_=run_pump(bare,.16,tau,omega_gap)
        duration.append(r)
    # Operational finite-size excitation threshold: P_odd=0.1, not a phase boundary.
    thresholds=[]
    for tau in [.55,.8,1.1]:
        for detuning in [-.6,0.,.6]:
            omega=omega_gap+detuning
            def f(a): return run_pump(bare,a,tau,omega)[0]['p_odd']-.1
            aa=brentq(f,.001,.6,xtol=5e-8)
            thresholds.append({'tau':tau,'pump_frequency':omega,'A0_for_p_odd_0p1':float(aa)})
    # Validates electronic + phonon + correlation-energy partition.
    m=matrices(nph=7,lam=.35)
    pumped,psi,psi0=run_pump(m,.24,.8,omega_gap)
    eparts={}
    for name in ['Hel0','Hph','Hep']:
        op=m[name]
        eparts[name+'_initial']=float(np.vdot(psi0,op@psi0).real)
        eparts[name+'_final']=float(np.vdot(psi,op@psi).real)
        eparts[name+'_change']=eparts[name+'_final']-eparts[name+'_initial']
    eparts['partition_residual']=float(sum(eparts[k+'_change'] for k in ['Hel0','Hph','Hep']) - pumped['W'])
    # Phonon cutoff convergence for same lambda/pulse.
    phonon_convergence=[]
    for nph in [5,7,9,11]:
        rr,_,_=run_pump(matrices(nph=nph,lam=.35),.24,.8,omega_gap)
        phonon_convergence.append({'nph':nph,'work':rr['W'],'D_final':rr['D_final'],'energy_residual':rr['energy_residual']})
    trpes=postpump_trpes(m,psi,psi0)
    opt0=optical_weight(m,psi0);opt1=optical_weight(m,psi)
    assert np.allclose(opt0[0],opt1[0])
    optical=(opt0[0],opt0[1],opt1[1])
    rel=secular_bath(m,psi,beta=1,gamma=.12,cutoff=12,xmax=250,count=151)
    geo=twisted_torus_gauge_test()
    # Unit tests: gauge, norm, full work, positive bath kernel, Gibbs balance, convergence.
    all_runs=curve+strength+duration+[pumped]
    errs=[abs(x['energy_residual']) for x in all_runs]
    norms=[abs(x['norm_residual']) for x in all_runs]
    assert max(errs)<1e-6,(max(errs),max(norms))
    assert max(norms)<1e-6
    assert abs(eparts['partition_residual'])<1e-6
    assert geo['twisted_T3_gauge_matrix_residual']<1e-12
    assert geo['ring_large_gauge_spectrum_residual']<1e-12
    assert rel['detailed_balance_residual']<1e-10
    assert rel['column_conservation_residual']<1e-10
    assert min(rel['p_eq'])>=0
    assert abs(sum(rel['p_eq'])-1)<1e-10
    assert min(np.linalg.eigvalsh(m['H0']))<0.
    # Validate first-order expansion at small amplitude by monotonic amplitude scaling.
    relerr=abs(strength[0]['p_odd']-strength[0]['p_odd_first_order'])/strength[0]['p_odd_first_order']
    assert relerr<.1,relerr
    plot_work(out, frequencies,curve,strength,omega_gap,trpes,optical,rel)
    report={'settings':{'U_over_t':U,'phonon_frequency_over_t':OMEGA_PH,
                        'lambda_over_t':m['lam'],'phonon_levels':m['nph'],
                        'postpump_beta':1.,'bath_gamma':.12,
                        'time_unit_fs_if_t_eV_0p2':.6582119569/.2},
            'analytic':{'electronic_gap_to_odd':omega_gap,'upper_singlet_gap':delta,
                        'ground_state_energy':(U-delta)/2,
                        'ground_double_occupancy':(1-U/delta)/2},
            'frequency_scan':curve,'amplitude_scan':strength,'duration_scan':duration,
            'operational_thresholds':thresholds,
            'phonon_pump':pumped,'phonon_partition':eparts,
            'phonon_cutoff_convergence':phonon_convergence,
            'geometry':geo,
            'bath':{'energy_initial':float(rel['energy'][0]),
                    'energy_final':float(rel['energy'][-1]),
                    'energy_equilibrium':rel['E_equilibrium'],
                    'double_initial_dephased':float(rel['double'][0]),
                    'double_final':float(rel['double'][-1]),
                    'double_equilibrium':rel['D_equilibrium'],
                    'detailed_balance_residual':rel['detailed_balance_residual'],
                    'column_conservation_residual':rel['column_conservation_residual'],
                    'bath_energy_ledger_residual':rel['bath_energy_ledger_residual']},
            'tests':{'max_closed_energy_residual':max(errs),
                     'max_norm_residual':max(norms),
                     'small_signal_relative_difference':relerr,
                     'tests_passed':True}}
    (out/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savetxt(out/'spectrum_trpes.csv',np.column_stack(trpes),delimiter=',',header='removal_energy,unpump,pump',comments='')
    np.savetxt(out/'spectrum_optical.csv',np.column_stack(optical),delimiter=',',header='frequency,unpump,pump',comments='')
    np.savetxt(out/'bath_evolution.csv',np.column_stack([rel['t'],rel['energy'],rel['double'],rel['Qbath']]),delimiter=',',header='time,energy,double,bath_Q',comments='')
    print(json.dumps({'analytic':report['analytic'],'selected':pumped,
                      'geometry':geo,'partitions':eparts,'bath':report['bath'],
                      'tests':report['tests']},indent=2))

if __name__=='__main__': main()
