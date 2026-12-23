#!/usr/bin/env python3
"""R2: interacting Hubbard ring, Kubo regression and electron-phonon parity.
Units hbar = t_h = 1. This is a finite-volume calculation, not a bulk transition.
"""
import argparse, json, numpy as np
from pathlib import Path
from numpy.linalg import eigh,norm
from scipy.integrate import solve_ivp,simpson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_mott as old

def bits(n,k):return [x for x in range(1<<n) if x.bit_count()==k]
def move(a,dest,origin):
    if not (a>>origin)&1 or (a>>dest)&1:return None
    mask=((1<<max(origin,dest))-(1<<(min(origin,dest)+1)))
    return a^(1<<origin)^(1<<dest), (-1)**((a&mask).bit_count())

def ring_mats(L=4,nup=2,ndn=2,U=8.,hop=1.,chi=None):
    states=[(u,d) for u in bits(L,nup) for d in bits(L,ndn)]
    idx={s:i for i,s in enumerate(states)}
    dim=len(states); Hu=np.zeros((dim,dim),complex); K=np.zeros_like(Hu)
    D=np.zeros_like(Hu); S=np.zeros_like(Hu); N=np.zeros_like(Hu)
    chi=np.zeros(L) if chi is None else np.asarray(chi)
    for ix,(u,d) in enumerate(states):
        double_count=sum(((u>>s)&1)*((d>>s)&1) for s in range(L))
        Hu[ix,ix]=U*double_count
        D[ix,ix]=double_count/L
        spin=sum((-1)**s*(((u>>s)&1)-((d>>s)&1)) for s in range(L))
        charge=sum((-1)**s*(((u>>s)&1)+((d>>s)&1)) for s in range(L))
        S[ix,ix]=(spin/(2*L))**2; N[ix,ix]=(charge/L)**2
        for src in range(L):
            dest=(src+1)%L
            for species in (0,1):
                res=move(u if species==0 else d,dest,src)
                if res is None:continue
                bb,sgn=res; st=(bb,d) if species==0 else (u,bb)
                K[idx[st],ix]+=sgn*np.exp(1j*(chi[dest]-chi[src]))
    HC=-hop*(K+K.conj().T); HS=-1j*hop*(K-K.conj().T)
    return {'H0':Hu+HC,'Hu':Hu,'hc':HC,'hs':HS,'D':D,'S':S,'N':N,
        'states':states,'L':L,'dim':dim,'U':U,'hop':hop}

def H(m,a):return m['Hu']+m['hc']*np.cos(a)+m['hs']*np.sin(a)
def Ha(m,a):return -m['hc']*np.sin(a)+m['hs']*np.cos(a)
def expectation(x,A):return float(np.vdot(x,A@x).real)

def charge_gap():
    def e0(up,dn):return float(eigh(ring_mats(4,up,dn)['H0'])[0][0])
    sectors={}
    for N in (3,4,5):
        levels=[{'up':up,'down':N-up,'energy':e0(up,N-up)} for up in range(5) if 0<=N-up<=4]
        sectors[str(N)]=levels
    e3=min(x['energy'] for x in sectors['3'])
    e4=min(x['energy'] for x in sectors['4'])
    e5=min(x['energy'] for x in sectors['5'])
    return {'E_N3':e3,'E_N4':e4,'E_N5':e5,'charge_gap':e5+e3-2*e4,'all_spin_sectors':sectors}

def pump_ring(m,amp,tau,omega):
    eg,V=eigh(m['H0']);g=V[:,0];t0,t1=-8*tau,8*tau
    def rhs(t,y):
        a,ad=old.pulse(t,amp,tau,omega)
        psi=y[:-1];return np.r_[-1j*H(m,a)@psi,complex(expectation(psi,Ha(m,a))*ad)]
    tt=np.linspace(t0,t1,251)
    out=solve_ivp(rhs,(t0,t1),np.r_[g,[0j]],method='DOP853',t_eval=tt,rtol=1e-10,atol=2e-12)
    if not out.success:raise RuntimeError(out.message)
    vv=out.y[:-1,:].T
    a=np.array([old.pulse(t,amp,tau,omega)[0] for t in tt])
    D=np.array([expectation(v,m['D']) for v in vv]);S=np.array([expectation(v,m['S']) for v in vv]);N=np.array([expectation(v,m['N']) for v in vv]);
    E=np.array([expectation(v,H(m,aa)) for v,aa in zip(vv,a)]);J=np.array([expectation(v,-Ha(m,aa)) for v,aa in zip(vv,a)]);W=out.y[-1,:].real
    summary={'L':4,'nup':2,'ndown':2,'U':m['U'],'amp':amp,'tau':tau,'omega':omega,
       'E_initial':float(E[0]),'E_final':float(E[-1]),'work':float(W[-1]),
       'energy_residual':float(E[-1]-E[0]-W[-1]),
       'max_norm_error':float(max(abs(np.sum(abs(vv)**2,axis=1)-1))),
       'D_initial':float(D[0]),'D_final':float(D[-1]),
       'S_pi_initial':float(S[0]),'S_pi_final':float(S[-1]),
       'N_pi_initial':float(N[0]),'N_pi_final':float(N[-1])}
    return summary,np.column_stack([tt,D,S,N,E,W,J])

def geometry_ring(m):
    rng=np.random.default_rng(20261120);chi=rng.normal(size=4)
    gauged=ring_mats(chi=chi)
    G=np.diag([np.exp(1j*sum(chi[s]*(((u>>s)&1)+((d>>s)&1)) for s in range(4))) for u,d in m['states']])
    covariance=norm(gauged['H0']-G@m['H0']@G.conj().T,ord=np.inf)
    a=.27; periodicity=max(abs(eigh(H(m,a))[0]-eigh(H(m,a+2*np.pi/4))[0]))
    return {'full_Fock_gauge_residual':float(covariance),'interacting_flux_spectral_residual':float(periodicity)}

def kubo_check():
    m=old.matrices(nph=1,lam=0);E,V=eigh(m['H0']);g=V[:,0]
    J=-old.dha(m,0);tau=.8;om=(8+np.sqrt(80))/2;tf=8*tau;ti=-tf;eps=.0005
    _,p,_=old.run_pump(m,eps,tau,om);_,q,_=old.run_pump(m,-eps,tau,om)
    jp=expectation(p,-old.dha(m,old.pulse(tf,eps,tau,om)[0]))
    jm=expectation(q,-old.dha(m,old.pulse(tf,-eps,tau,om)[0]))
    numerical=(jp-jm)/(2*eps)
    grid=np.linspace(ti,tf,20001)
    f=np.exp(-.5*(grid/tau)**2)*np.cos(om*grid)
    weight=np.abs(V.conj().T@J@g)**2
    chi=-2*np.sum(weight[:,None]*np.sin((E[:,None]-E[0])*(tf-grid)[None,:]),axis=0)
    exact=float(-simpson(chi*f,x=grid)-expectation(g,-m['hc'])*f[-1])
    return {'direct_finite_difference':numerical,'corrected_Kubo':exact,
            'relative_discrepancy':abs(numerical-exact)/abs(exact),'old_wrong_sign':-exact}

def parity_check():
    m=old.matrices(nph=7,lam=.35);amp=.24;tau=.8;om=(8+np.sqrt(80))/2
    rp,_,_=old.run_pump(m,amp,tau,om);rm,_,_=old.run_pump(m,-amp,tau,om)
    Pe=np.diag([1,1,-1]);Pb=np.diag([(-1)**n for n in range(7)]);P=np.kron(Pe,Pb)
    return {'Hamiltonian_parity_residual':float(norm(P@old.ham(m,amp)@P-old.ham(m,-amp),ord=np.inf)),
            'D_amplitude_reversal_residual':abs(rp['D_final']-rm['D_final']),
            'W_amplitude_reversal_residual':abs(rp['W']-rm['W'])}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'));args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    m=ring_mats();vals,V=eigh(m['H0']);J=-Ha(m,0);weights=np.abs(V.conj().T@J@V[:,0])**2
    peaks=[{'frequency':float(vals[i]-vals[0]),'oscillator_strength':float(weights[i])} for i in range(1,len(vals)) if weights[i]>1e-9 and vals[i]>vals[0]+1e-9]
    peaks.sort(key=lambda x:x['frequency']);omega=peaks[0]['frequency']
    summ,series=pump_ring(m,.42,.85,omega)
    tests={'ring':summ,'equilibrium_gap':charge_gap(),'optical_allowed':peaks,'gauge':geometry_ring(m),'kubo':kubo_check(),'parity':parity_check()}
    assert abs(summ['energy_residual'])<1e-7 and summ['max_norm_error']<1e-7
    assert tests['equilibrium_gap']['charge_gap']>0
    assert tests['gauge']['full_Fock_gauge_residual']<1e-11
    assert tests['gauge']['interacting_flux_spectral_residual']<1e-10
    assert tests['kubo']['relative_discrepancy']<2e-5
    assert tests['parity']['Hamiltonian_parity_residual']<1e-12
    assert tests['parity']['D_amplitude_reversal_residual']<5e-9
    assert tests['parity']['W_amplitude_reversal_residual']<5e-9
    tests['all_assertions_passed']=True
    (args.out/'r2_verification.json').write_text(json.dumps(tests,indent=2)+'\n')
    np.savetxt(args.out/'ring_pump_dynamics.csv',series,delimiter=',',header='time,D_per_site,S_pi,N_pi,E,W,current',comments='')
    fig,ax=plt.subplots(figsize=(7,4.1))
    for col,lab in [(1,'double occupancy per site'),(2,'staggered spin correlation'),(3,'staggered charge correlation')]:ax.plot(series[:,0],series[:,col],label=lab)
    ax.set(xlabel='time (hbar/t)',ylabel='finite-ring observable',title='Exact Hubbard ring pump response (L=4, U/t=8)')
    ax2=ax.twinx();ax2.plot(series[:,0],series[:,5],ls='--',color='gray',alpha=.6,label='absorbed work')
    ax2.set_ylabel('work (t)');h,lab=ax.get_legend_handles_labels();h2,lab2=ax2.get_legend_handles_labels();ax.legend(h+h2,lab+lab2,fontsize=7,loc='upper left');fig.tight_layout();fig.savefig(args.out/'figure5_interacting_ring.png',dpi=170);plt.close(fig)
    print(json.dumps(tests,indent=2))
if __name__=='__main__':main()
