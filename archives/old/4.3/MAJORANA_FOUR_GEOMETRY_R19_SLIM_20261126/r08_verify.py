#!/usr/bin/env python3
"""R08: explicit parent-BCS / three-channel nanowire / Z2-seam, exact
Schur complement and two-lead Mahaux--Weidenmueller scattering tests.
Units: t_wire=1, k_B=1, e^2/h=1. All data are synthetic model outputs.
"""
import json
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, solve, svdvals
from scipy.special import expit

sx=np.array([[0,1],[1,0]],complex)
sy=np.array([[0,-1j],[1j,0]],complex)
si=np.eye(2,dtype=complex)
isy=1j*sy

@dataclass
class Params:
    N:int=8
    M:int=3
    t_n:float=1.0
    mu_n:float=-1.0
    alpha:float=0.45
    Vz:float=0.90
    ty:float=0.08
    t_sc:float=0.14
    mu_sc:float=0.
    eta:float=0.33
    U:float=2.2
    beta:float=12.0
    sigma:float=0.04
    seed:int=1708
    mix:float=0.45
    tol:float=2e-8
    maxiter:int=160

class Device:
    def __init__(self,p,theta=(0.22,0.31,-0.27),seam=0.0,exchange=True):
        self.p=p; self.theta=tuple(theta); self.seam=seam; self.exchange=exchange
        self.P=np.eye(p.M)[::-1,:] if exchange else np.eye(p.M)
        self.ns=p.N*p.M*2
        self.ne=2*self.ns
        self.rng=np.random.default_rng(p.seed)
        self.disorder=self.rng.normal(0,p.sigma,size=(p.N,p.M))
        phi=np.r_[0,np.cumsum(np.array(theta))]
        assert p.N%4==0
        self.phases=phi[(np.arange(p.N)//(p.N//4))]
        self.h=self.electron_hamiltonian()
        self.normal=[]
        self.parent=[]
        for j in range(p.N):
            for m in range(p.M):
                self.normal.append([self.idx(0,j,m,s) for s in range(2)])
                self.parent.append([self.idx(1,j,m,s) for s in range(2)])
        self.wire_e=np.array([z for x in self.normal for z in x],dtype=int)
        self.sc_e=np.array([z for x in self.parent for z in x],dtype=int)
        self.wire_bdg=np.r_[self.wire_e,self.wire_e+self.ne]
        self.sc_bdg=np.r_[self.sc_e,self.sc_e+self.ne]

    def idx(self,r,j,m,s):
        return r*self.ns+2*(j*self.p.M+m)+s

    def electron_hamiltonian(self):
        p=self.p; h=np.zeros((self.ne,self.ne),complex)
        for r in range(2):
            for j in range(p.N):
                for m in range(p.M):
                    ix=[self.idx(r,j,m,s) for s in range(2)]
                    onsite=(( -p.mu_n+self.disorder[j,m])*si + p.Vz*sx) if r==0 else (-p.mu_sc)*si
                    h[np.ix_(ix,ix)]+=onsite
                    if r==0 and m<p.M-1:
                        iy=[self.idx(r,j,m+1,s) for s in range(2)]
                        h[np.ix_(ix,iy)]+=-p.ty*si
                        h[np.ix_(iy,ix)]+=-p.ty*si
                    if j<p.N-1:
                        iy=[self.idx(r,j+1,m,s) for s in range(2)]
                        hop= (-p.t_n*si+1j*p.alpha*sy) if r==0 else -p.t_sc*si
                        h[np.ix_(ix,iy)]+=hop
                        h[np.ix_(iy,ix)]+=hop.conj().T
                    else:
                        for mp in range(p.M):
                            if not self.P[m,mp]: continue
                            iy=[self.idx(r,0,mp,s) for s in range(2)]
                            hop= self.seam*((-p.t_n*si+1j*p.alpha*sy) if r==0 else -p.t_sc*si)*self.P[m,mp]
                            h[np.ix_(ix,iy)]+=hop
                            h[np.ix_(iy,ix)]+=hop.conj().T
                    if r==0:
                        iy=[self.idx(1,j,m,s) for s in range(2)]
                        h[np.ix_(ix,iy)]+=p.eta*si
                        h[np.ix_(iy,ix)]+=p.eta*si
        assert np.max(np.abs(h-h.conj().T))<1e-12
        return h

    def bdg(self, amplitudes):
        p=self.p; D=np.zeros_like(self.h)
        for j in range(p.N):
            for m in range(p.M):
                ix=[self.idx(1,j,m,s) for s in range(2)]
                D[np.ix_(ix,ix)]=amplitudes[j,m]*np.exp(1j*self.phases[j])*isy
        H=np.block([[self.h,D],[D.conj().T,-self.h.T]])
        return H

    def update(self, H):
        p=self.p
        e,u=eigh(H,check_finite=False)
        occ=expit(-p.beta*e)
        # R_ab = <Psi_b^dagger Psi_a>
        R=(u*occ)@u.conj().T
        a=np.zeros((p.N,p.M))
        imag_lag=0.
        for j in range(p.N):
            for m in range(p.M):
                up=self.idx(1,j,m,0)
                dn=self.idx(1,j,m,1)
                F=R[up,dn+self.ne] # <a_down a_up>
                val=-p.U*F*np.exp(-1j*self.phases[j])
                a[j,m]=val.real
                imag_lag=max(imag_lag,abs(val.imag))
        return a,imag_lag

    def solve_gap(self):
        p=self.p
        a=np.full((p.N,p.M),0.85)
        history=[]
        for it in range(p.maxiter):
            H=self.bdg(a)
            target,imaglag=self.update(H)
            error=float(np.max(np.abs(target-a)))
            history.append(error)
            if error<p.tol: break
            a=(1-p.mix)*a +p.mix*target
        H=self.bdg(a)
        target,imaglag=self.update(H)
        result={'iterations':it+1,'gap_residual':float(np.max(np.abs(a-target))),
                'transverse_gap_phase_residual':float(imaglag),'gap_min':float(a.min()),'gap_max':float(a.max()),
                'converged':bool(np.max(np.abs(a-target))<p.tol)}
        return H,a,result

def transport(H,dev,energy=0.0,gamma=0.08):
    ne=dev.ne
    # contact electron channels: two spins at j=0 and at j=N-1, central wire m=1
    contact=[]
    for j in (0,dev.p.N-1):
        ix=[dev.idx(0,j,dev.p.M//2,s) for s in range(2)]
        contact.extend(ix+[z+ne for z in ix])
    W=np.zeros((2*ne,len(contact)),complex)
    for j,k in enumerate(contact): W[k,j]=np.sqrt(gamma)
    ww=W@W.conj().T
    S=np.eye(len(contact))-2j*W.conj().T@solve((energy*np.eye(2*ne)-H+1j*ww),W,assume_a='gen',check_finite=False)
    # (out, in), each lead ordering electron e[2], hole h[2]
    def block(leada,parta,leadb,partb):
        aa=4*leada+(0 if parta=='e' else 2)+np.arange(2)
        bb=4*leadb+(0 if partb=='e' else 2)+np.arange(2)
        return np.sum(np.abs(S[np.ix_(aa,bb)])**2)
    GLL=2-block(0,'e',0,'e')+block(0,'h',0,'e')
    GRL=block(1,'h',0,'e')-block(1,'e',0,'e')
    unitarity=float(np.linalg.norm(S.conj().T@S-np.eye(8),ord=2))
    return S, {'E':energy,'G_LL':float(GLL),'G_RL':float(GRL),'R_he_LL':float(block(0,'h',0,'e')),
               'T_he_RL':float(block(1,'h',0,'e')),'T_ee_RL':float(block(1,'e',0,'e')),
               'S_unitarity_norm':unitarity}, W

def schur(H, dev, energy, W):
    w=dev.wire_bdg; p=dev.sc_bdg
    Hn=H[np.ix_(w,w)]; Hs=H[np.ix_(p,p)]; T=H[np.ix_(w,p)]
    gsc=float(np.min(np.abs(eigh(Hs,eigvals_only=True))))
    z=complex(energy)
    sigz=T@solve((z*np.eye(len(p))-Hs),T.conj().T,check_finite=False)
    sig0=-T@solve(Hs,T.conj().T,check_finite=False)
    normt=svdvals(T)[0]
    diff=float(svdvals(sigz-sig0)[0])
    bound=float(abs(z)*normt**2/(gsc*(gsc-abs(z))))
    assert abs(z)<gsc
    # Two lead scattering is exactly reducible (no external coupling directly to parent)
    wn=W[w,:]
    ww=wn@wn.conj().T
    gred=solve(z*np.eye(len(w))-Hn-sigz+1j*ww,wn,check_finite=False)
    sred=np.eye(W.shape[1])-2j*wn.conj().T@gred
    sfull,_,_=transport(H,dev,energy=energy)
    return {'parent_gap':gsc,'hybrid_coupling_norm':float(normt),'self_energy_diff_norm':diff,
        'rigorous_bound':bound,'bound_satisfied':bool(diff<=bound+1e-11),
        'full_reduced_S_residual':float(np.linalg.norm(sfull-sred,2)),
        'parent_gap_positive':bool(gsc>0)}

def majorana_phs(H):
    n=H.shape[0]//2
    C=np.zeros_like(H)
    C[:n,n:]=np.eye(n)
    C[n:,:n]=np.eye(n)
    return float(np.linalg.norm(H+C@H.conj()@C,ord='fro'))

def parity_sign(H):
    n=H.shape[0]//2
    W=np.block([[np.eye(n),np.eye(n)],[-1j*np.eye(n),1j*np.eye(n)]])
    A=(-.5j)*(W@H@W.conj().T)
    imag=float(np.max(np.abs(A.imag)))
    A=A.real
    skew=float(np.max(np.abs(A+A.T)))
    # Pfaffian elimination sign in the fixed (grouped) Majorana order.
    A=A.copy(); sign=1; logabs=0
    for k in range(0,2*n,2):
        idx=k+1+np.argmax(np.abs(A[k,k+1:]))
        if abs(A[k,idx])<1e-11:return 0,logabs,imag,skew
        if idx!=k+1:
            A[[k+1,idx],:]=A[[idx,k+1],:]
            A[:,[k+1,idx]]=A[:,[idx,k+1]]
            sign*=-1
        a=A[k,k+1]
        sign*=np.sign(a); logabs+=np.log(abs(a))
        if k+2<2*n:
            v=A[k,k+2:]; q=A[k+1,k+2:]
            A[k+2:,k+2:]-=(np.outer(v,q)-np.outer(q,v))/a
    return int(sign),float(logabs),imag,skew


def three_channel_exchange_benchmark(N=8, g=2.0):
    """Exact homogeneous t=Delta zero-mu three channel Majorana ring:
    B=g*Q where Q is a permutation, and a bounded diagonal perturbation.
    """
    M=3; dim=N*M
    P=np.eye(M)[::-1,:]
    Q0=np.zeros((dim,dim)); Q1=np.zeros((dim,dim))
    for j in range(N):
        for m in range(M):
            if j<N-1:
                Q0[j*M+m,(j+1)*M+m]=1
                Q1[j*M+m,(j+1)*M+m]=1
            else:
                for mp in range(M):
                    Q0[j*M+m,mp]=float(m==mp)
                    Q1[j*M+m,mp]=P[m,mp]
    d0=np.linalg.det(Q0);d1=np.linalg.det(Q1)
    assert abs(d0)==1 and abs(d1)==1
    assert int(round(d1/d0))==-1
    rng=np.random.default_rng(9)
    mu=rng.uniform(-0.4,0.4,size=dim)
    result={}
    for name,Q in [('untwisted',Q0),('twisted',Q1)]:
        B=g*Q+np.diag(mu)
        s=svdvals(B)
        detsign=float(np.linalg.slogdet(B)[0])
        assert s[-1]>=g-np.max(abs(mu))-1e-11
        result[name]={'minimum_excitation':float(s[-1]),'detB_sign':int(detsign),
                      'gap_lower_bound':float(g-np.max(abs(mu)))}
    assert result['untwisted']['detB_sign']*result['twisted']['detB_sign']==-1
    return {'clean_untwisted_permutation_determinant':int(round(d0)),
            'clean_twisted_permutation_determinant':int(round(d1)),
            'det_ratio':-1,'theorem':'For B=gQ+diag(mu) with |mu|_max<g, the finite-ring parity ratio is det(P)=-1 and min singular value >=g-|mu|_max.',
            'disorder':mu.tolist(),'bond':g,'simulated':result}

def thermal_phase_force(H,dev,amplitudes):
    """Free-energy derivative at fixed self-consistent amplitudes; exact
    envelope theorem applies to the constrained gap equation at stationarity.
    """
    p=dev.p
    def free_energy(Hm):
        e=eigh(Hm,eigvals_only=True)
        return float(-np.sum(np.logaddexp(p.beta*e[e>0]/2,-p.beta*e[e>0]/2))/p.beta)
    e,u=eigh(H,check_finite=False)
    tanh=np.tanh(p.beta*e/2)
    R=(u*tanh)@u.conj().T
    ans=[]
    for direction in range(3):
        # Frozen amplitudes, differentiate phases; change only SC pairing terms.
        dt=1e-5
        angles=np.array(dev.theta)
        plus=angles.copy();plus[direction]+=dt
        minus=angles.copy();minus[direction]-=dt
        Hp=Device(p,theta=tuple(plus),seam=dev.seam,exchange=dev.exchange).bdg(amplitudes)
        Hm=Device(p,theta=tuple(minus),seam=dev.seam,exchange=dev.exchange).bdg(amplitudes)
        dh=(Hp-Hm)/(2*dt)
        analytic=-0.25*float(np.trace(R@dh).real)
        fd=(free_energy(Hp)-free_energy(Hm))/(2*dt)
        assert abs(analytic-fd)<1e-7,(analytic,fd)
        ans.append({'phase':direction+1,'analytic_force':analytic,'finite_difference_force':float(fd),
                    'residual':abs(analytic-fd)})
    return ans


def fixed_parent_seam_homotopy(p,amp):
    """A continuous class-D seam-hopping interpolation with pinned parent
    gap amplitudes. Not a self-consistent gap sweep at intermediate lambda.
    """
    d0=Device(p,seam=.42,exchange=False)
    d1=Device(p,seam=.42,exchange=True)
    H0=d0.bdg(amp);H1=d1.bdg(amp)
    s0=parity_sign(H0)[0];s1=parity_sign(H1)[0]
    assert s0*s1==-1,(s0,s1)
    a,b=0.,1.
    for _ in range(32):
        mid=(a+b)/2
        HM=(1-mid)*H0+mid*H1
        sm=parity_sign(HM)[0]
        if sm==s0: a=mid
        elif sm==s1: b=mid
        else:
            a=max(0.,mid-1e-9);b=min(1.,mid+1e-9);break
    z=(a+b)/2
    H=(1-z)*H0+z*H1
    ec=eigh(H,eigvals_only=True)
    trace=[]
    for x in np.linspace(0,1,51):
        hx=(1-x)*H0+x*H1
        ev=eigh(hx,eigvals_only=True)
        trace.append({'lambda':float(x),'E_min':float(ev[len(ev)//2]),'pf_sign':parity_sign(hx)[0]})
    return {'endpoint_pf_signs':[s0,s1], 'lambda_bracket':[a,b],
            'spectral_scan':trace,
            'midpoint_positive_energy':float(ec[len(ec)//2]),
            'path':'H(lambda)=(1-lambda) H_ordinary + lambda H_exchange; both endpoints use the same twisted-endpoint gap amplitudes. Intermediate amplitudes are pinned, not self-consistently solved.',
            'conclusion':'Every continuous class-D interpolating path with opposite finite-Pfaffian signs must pass through a zero eigenvalue.'}

def run():
    p=Params()
    out=Path(__file__).parent
    data={'params':vars(p),'theta':[0.22,0.31,-0.27], 'geometry':'3 radial channels x 8 angular sites, SC parent with four phase-biased arcs, Z2 channel exchange seam'}
    devices={}
    for typ,seam,exchange in [('open',0.,True),('untwisted',0.42,False),('twisted',0.42,True)]:
        dev=Device(p,seam=seam,exchange=exchange)
        H,a,gap=dev.solve_gap()
        assert gap['converged'],f'gap solve did not converge for {typ}: {gap}'
        assert gap['gap_min']>0, gap
        phs=majorana_phs(H)
        assert phs<1e-10,phs
        evals=eigh(H,eigvals_only=True)
        assert np.max(np.abs(evals+evals[::-1]))<1e-10
        pf=parity_sign(H)
        assert pf[2]<1e-10 and pf[3]<1e-10
        S0,tr0,W=transport(H,dev,0.0)
        Splus,trp,_=transport(H,dev,0.06)
        Sminus,trm,_=transport(H,dev,-0.06)
        Pc=np.zeros((8,8))
        for lead in range(2):
            for s in range(2):
                aidx=4*lead+s; bidx=4*lead+s+2
                Pc[aidx,bidx]=Pc[bidx,aidx]=1
        sr=float(np.linalg.norm(Splus-Pc@Sminus.conj()@Pc,ord=2))
        assert tr0['S_unitarity_norm']<1e-10 and sr<1e-10,(tr0,sr)
        bridge=schur(H,dev,0.06,W)
        assert bridge['bound_satisfied'] and bridge['full_reduced_S_residual']<1e-10,bridge
        # a frequency interval and conductance curves
        grid=np.linspace(-0.32,0.32,25)
        curve=[]
        for energy in grid:
            _,v,_=transport(H,dev,float(energy))
            curve.append(v)
        de={'gap':gap,'phs_residual':phs,'smallest_positive_full':float(evals[len(evals)//2]),
            'pfaffian_sign':pf[0],'pfaffian_log_abs':pf[1],
            'zero_bias':tr0,'scattering_phs_residual':sr,'schur':bridge,
            'conductance_curve':curve,'gap_amplitudes':a.tolist(),
            'normal_disorder':dev.disorder.tolist()}
        devices[typ]=de
        print(typ,'iter',gap['iterations'],'gap',gap['gap_min'],gap['gap_max'],'e0',de['smallest_positive_full'],'pf',pf[0], 'G',tr0['G_LL'],tr0['G_RL'],'Sc residual',bridge['full_reduced_S_residual'])
    data['devices']=devices
    data['three_channel_exact_benchmark']=three_channel_exchange_benchmark()
    data['fixed_gap_seam_homotopy']=fixed_parent_seam_homotopy(p,np.array(devices['twisted']['gap_amplitudes']))
    dev_force=Device(p,seam=0.42,exchange=True)
    amp=np.array(devices['twisted']['gap_amplitudes'])
    data['three_phase_thermodynamic_force']=thermal_phase_force(dev_force.bdg(amp),dev_force,amp)
    # Exactly solvable trivial spinful Andreev level, zero at Vz=sqrt(eps^2+delta^2)
    eps=0.31; delta=0.44; V=np.hypot(eps,delta)
    h=eps*si+V*sx
    D=delta*isy
    Hdot=np.block([[h,D],[D.conj().T,-h.T]])
    dot_e=eigh(Hdot,eigvals_only=True)
    assert np.max(np.abs(dot_e))>0 and np.min(abs(dot_e))<1e-12
    # The same local dot produces an explicit zero-bias Andreev conductance peak.
    dotW=np.eye(4,dtype=complex)*np.sqrt(0.08)
    dotcurve=[]
    for en in np.linspace(-0.25,0.25,51):
        sd=np.eye(4)-2j*dotW.conj().T@solve(en*np.eye(4)-Hdot+1j*dotW@dotW.conj().T,dotW,check_finite=False)
        rhee=float(np.sum(np.abs(sd[2:4,0:2])**2))
        reee=float(np.sum(np.abs(sd[0:2,0:2])**2))
        dotcurve.append({'E':float(en),'G_LL':float(2-reee+rhee)})
    assert dotcurve[25]['G_LL']>dotcurve[35]['G_LL'],dotcurve
    data['local_andreev_counterexample']={'eps':eps,'delta':delta,'Vz':V,'eigenvalues':dot_e.tolist(),
        'zero_bias_conductance':dotcurve[25]['G_LL'],'lead_gamma':0.08,'conductance_curve':dotcurve,
        'conclusion':'A local non-topological spinful dot has an exact zero Andreev level and a local zero-bias conductance maximum at fine tuning; neither is a bulk class-D invariant.'}
    with (out/'r08_results.json').open('w') as f:json.dump(data,f,indent=2)
    try:
        import matplotlib.pyplot as plt
        fig,axs=plt.subplots(2,1,figsize=(7.2,8.4),constrained_layout=True)
        for kind in devices:
            curve=devices[kind]['conductance_curve']
            axs[0].plot([v['E'] for v in curve],[v['G_LL'] for v in curve],label=kind)
            axs[1].plot([v['E'] for v in curve],[v['G_RL'] for v in curve],label=kind)
        axs[0].set_ylabel(r'$G_{LL}$ ($e^2/h$)')
        axs[1].set_ylabel(r'$G_{RL}$ ($e^2/h$)')
        axs[1].set_xlabel('Energy / normal hopping')
        axs[0].set_title('Self-consistent parent-BCS and three-channel ring: synthetic transport')
        for ax in axs:
            ax.axvline(0,linestyle=':',lw=0.8)
            ax.legend(fontsize=8)
            ax.grid(alpha=0.2)
        fig.savefig(out/'figures'/'r08_two_contact_transport.pdf',bbox_inches='tight')
        plt.close(fig)
        fig,ax=plt.subplots(figsize=(7.2,3.6),constrained_layout=True)
        for kind in devices:
            arr=np.array(devices[kind]['gap_amplitudes'])
            ax.plot(np.arange(p.N),arr.mean(axis=1),marker='o',label=kind)
        ax.set_title('Constrained BCS gap amplitude in four phase-biased islands')
        ax.set_xlabel('Angular site j')
        ax.set_ylabel('SC parent gap amplitude / normal hopping')
        ax.legend(fontsize=8);ax.grid(alpha=.2)
        fig.savefig(out/'figures'/'r08_parent_gap_profile.pdf',bbox_inches='tight')
        plt.close(fig)
        fig,ax=plt.subplots(figsize=(7.2,3.4),constrained_layout=True)
        ax.plot([v['E'] for v in dotcurve],[v['G_LL'] for v in dotcurve])
        ax.set_title('Local, topologically trivial dot: exactly tuned Andreev zero')
        ax.set_xlabel('Bias energy / normal hopping')
        ax.set_ylabel(r'$G_{LL}$ ($e^2/h$)')
        ax.grid(alpha=.2)
        fig.savefig(out/'figures'/'r08_local_andreev_false_positive.pdf',bbox_inches='tight')
        plt.close(fig)
        fig,ax=plt.subplots(figsize=(7.2,3.4),constrained_layout=True)
        scan=data['fixed_gap_seam_homotopy']['spectral_scan']
        ax.plot([v['lambda'] for v in scan],[v['E_min'] for v in scan],marker='.',markersize=2)
        r=data['fixed_gap_seam_homotopy']['lambda_bracket']
        ax.axvline(sum(r)/2,linestyle=':',linewidth=1,label='Pfaffian-forced crossing')
        ax.set_xlabel(r'Ordinary-to-exchange seam interpolation $\lambda$')
        ax.set_ylabel('Smallest positive BdG energy / $t_w$')
        ax.set_title('Finite parent-BCS BdG: fixed-gap seam homotopy')
        ax.legend(fontsize=8);ax.grid(alpha=.2)
        fig.savefig(out/'figures'/'r08_seam_homotopy_crossing.pdf',bbox_inches='tight')
        plt.close(fig)
    except Exception as ex:
        print('FIGURE GENERATION FAILURE',repr(ex));raise
    print('R08_PASS');return data

if __name__=='__main__':run()
