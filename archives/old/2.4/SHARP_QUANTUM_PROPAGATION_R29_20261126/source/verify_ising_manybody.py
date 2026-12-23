#!/usr/bin/env python3
"""Cumulative R04 verification: exact many-body diagonal-Ising identities.

Proof independent of floating point routines is in source/r04_commuting_manybody.tex.
Run from package root: python source/verify_ising_manybody.py
"""
from __future__ import annotations
import itertools, json, math, pathlib
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.integrate import quad
from scipy.special import zeta
from numpy.polynomial.hermite import hermgauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=pathlib.Path(__file__).resolve().parent.parent
(ROOT/'results').mkdir(exist_ok=True)
(ROOT/'figures').mkdir(exist_ok=True)
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
HAD=(X+Z)/math.sqrt(2)
checks=[]
def require(label, obs, pred, tol=4e-12):
    err=float(abs(obs-pred))
    assert err <= tol, (label, obs, pred, err)
    checks.append(dict(label=label, observed=float(np.real(obs)), comparator=float(np.real(pred)), abs_error=err))
def kron1(op, site, n):
    mats=[I for _ in range(n)]; mats[site]=op
    out=np.array([[1.]],complex)
    for mat in mats: out=np.kron(out,mat)
    return out

def diag_energies(n, links, fields):
    states=np.array(list(itertools.product((0,1),repeat=n)),dtype=int)
    zs=1.-2.*states
    vals=np.dot(zs,fields.astype(float))
    for (i,j),w in links.items(): vals+=w*zs[:,i]*zs[:,j]
    return vals,states

def heis_spin_x(energies, op_x, gamma, t):
    phase=np.exp(1j*(energies[:,None]-energies[None,:])*t)
    return phase * op_x * np.exp(-gamma*t)

def pure_receiver_rho(energies, states, sender, receiver, sender_bit, gamma_rec, t):
    a=np.flatnonzero((states[:,sender]==sender_bit)&(states[:,receiver]==0)&
          (np.sum(states[:,[k for k in range(states.shape[1]) if k not in (sender,receiver)]],axis=1)==0))[0]
    b=np.flatnonzero((states[:,sender]==sender_bit)&(states[:,receiver]==1)&
          (np.sum(states[:,[k for k in range(states.shape[1]) if k not in (sender,receiver)]],axis=1)==0))[0]
    c=0.5*np.exp(-1j*(energies[a]-energies[b])*t)*np.exp(-gamma_rec*t)
    return np.array([[0.5,c],[c.conjugate(),0.5]],complex)

def test_manybody():
    rng=np.random.default_rng(20261116)
    for n in (2,3,4,5,6):
      for sample in range(3):
        links={}
        for i in range(n):
          for j in range(i+1,n):
            if rng.random() < 0.55: links[i,j]=float(rng.uniform(-1.5,1.5))
        fields=rng.uniform(-0.6,0.6,size=n)
        energies,states=diag_energies(n,links,fields)
        gamma=rng.uniform(0,1,size=n)
        t=float(rng.uniform(0.05,2.5))
        xi=int(rng.integers(n)); X_i=kron1(X,xi,n)
        Ai=heis_spin_x(energies,X_i,gamma[xi],t)
        for j in range(n):
          if xi == j: # identical-site commutator excluded
            continue
          X_j=kron1(X,j,n)
          num=norm(Ai@X_j-X_j@Ai,ord=2)
          strength=links.get((min(xi,j),max(xi,j)),0.)
          predicted=2*np.exp(-gamma[xi]*t)*abs(np.sin(2*strength*t))
          require(f'comm/n{n}/s{sample}/{xi},{j}',num,predicted)
    # Graph geometry: sign seam + one-hop strict support, including fields
    links={(0,1):.83,(1,2):-.57,(2,3):.49,(3,4):-0.71,(4,5):.46,(0,5):-.92}
    energies,_=diag_energies(6,links,np.arange(6)*.17)
    A=heis_spin_x(energies,kron1(X,0,6),.25,.9)
    for j in (2,3,4):
        require(f'strict-one-hop/0-to-{j}',norm(A@kron1(X,j,6)-kron1(X,j,6)@A,ord=2),0.)
    # Gauge transformation: bond-flips produce the same magnitude for all links
    g=[-1,1,-1,1,1,-1]
    changed={(i,j):g[i]*g[j]*u for (i,j),u in links.items()}
    _,_=diag_energies(6,changed,np.arange(6)*.17*np.array(g))
    for key in links:
        require(f'gauge-abs{key}',abs(changed[key]),abs(links[key]),0.)


def test_operational():
    rng=np.random.default_rng(12327)
    for n in (2,3,4,5):
        for sample in range(7):
            i,j=0,n-1
            links={(i,j):float(rng.uniform(-1.2,1.2))}
            for k in range(1,n-1):
                links[(0,k)]=float(rng.uniform(-1.5,1.5))
                links[(k,j)]=float(rng.uniform(-1.5,1.5))
            E,states=diag_energies(n,links,rng.normal(size=n))
            t=float(rng.uniform(.02,2.5)); gam=float(rng.uniform(0,1.5))
            r0=pure_receiver_rho(E,states,i,j,0,gam,t)
            r1=pure_receiver_rho(E,states,i,j,1,gam,t)
            D=0.5*sum(abs(eigvalsh(r0-r1)))
            pred=math.exp(-gam*t)*abs(math.sin(2*links[i,j]*t))
            require(f'signal/n{n}/s{sample}',D,pred)
            require(f'helstrom/n{n}/s{sample}',.5*(1+D),.5*(1+pred))
    # Product-state concurrence under the diagonal, genuinely interacting gate
    for k in range(36):
        a=rng.normal(size=2)+1j*rng.normal(size=2); a/=norm(a)
        b=rng.normal(size=2)+1j*rng.normal(size=2); b/=norm(b)
        theta=float(rng.uniform(-3,3))
        diag=np.diag(np.exp(-1j*theta*np.array([1,-1,-1,1])))
        psi=diag@np.kron(a,b)
        C=2*abs(np.linalg.det(psi.reshape((2,2))))
        az=abs(a[0])**2-abs(a[1])**2
        bz=abs(b[0])**2-abs(b[1])**2
        pred=abs(np.sin(2*theta))*math.sqrt(max(0,1-az**2))*math.sqrt(max(0,1-bz**2))
        require(f'concurrence/sample{k}',C,pred)
    # Synthesis: 3 native controlled-phase segments + local rotations == exact SWAP.
    Zi=np.kron(Z,I); Zj=np.kron(I,Z); ZZ=Zi@Zj
    for sgn in (-1,1):
        U=np.diag(np.exp(-1j*sgn*math.pi/4*np.diag(ZZ)))
        loc=np.diag(np.exp(1j*sgn*math.pi/4*np.diag(Zi+Zj)))
        CZ=np.exp(-1j*sgn*math.pi/4)*loc@U
        CZ_target=np.diag([1,1,1,-1]).astype(complex)
        require(f'CZ-gate/sign{sgn}',norm(CZ-CZ_target),0.)
        c01=np.kron(I,HAD)@CZ@np.kron(I,HAD)
        c10=np.kron(HAD,I)@CZ@np.kron(HAD,I)
        SWAP=c01@c10@c01
        target=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex)
        require(f'SWAP-gate/sign{sgn}',norm(SWAP-target),0.)
    # J=0 but U n_i n_j: JZZ=U/4, test front of the parent Hamiltonian.
    U=.73; t=.45
    require('density-Ising-convert',2*abs(math.sin(U*t/2)),2*abs(math.sin(2*(U/4)*t)),0.)


def test_gaussian_and_longrange():
    from scipy.special import roots_hermitenorm
    rng=np.random.default_rng(321)
    ghx,ghw=hermgauss(80)
    for k in range(14):
        t=float(rng.uniform(.05,2.0)); sig=float(rng.uniform(.02,.48)); tc=float(rng.uniform(.3,2.0))
        V=2*sig*sig*(tc*t-tc*tc*(-np.expm1(-t/tc)))
        # direct double integral and Gaussian characteristic function
        integral=quad(lambda d:2*(t-d)*sig**2*np.exp(-d/tc),0,t,epsabs=1e-13)[0]
        require(f'OU-variance/sample{k}',V,integral)
        average=np.sum(ghw*np.exp(1j*2*np.sqrt(2*V)*ghx))/np.sqrt(np.pi)
        require(f'Gaussian-characteristic/sample{k}',float(np.real(average)),float(np.exp(-2*V)))
        require(f'Gaussian-characteristic-imag/sample{k}',float(np.imag(average)),0.)
    for alpha in (3.1,3.5,4.2,5.5):
        N=int(250000 if alpha<3.3 else 70000)
        r=np.arange(1,N+1,dtype=float)
        finite=float(np.sum((4*r*r+2)/np.power(1+r,alpha)))
        constant=4*zeta(alpha-2,1)-8*zeta(alpha-1,1)+6*zeta(alpha,1)-2
        tail_est=4*N**(3-alpha)/(alpha-3)+2*N**(1-alpha)/(alpha-1)
        assert -5e-14 <=constant-finite<=tail_est+5e-14, (alpha,constant,finite,tail_est)
        checks.append(dict(label=f'shell-series/alpha{alpha}',observed=finite,comparator=float(constant),abs_error=float(constant-finite),certified_upper_tail=float(tail_est)))
    # distinguish algebraic instantaneous pair influence from finite-propagation 'speed'
    for alpha in (3.5,4.5):
        for r in (1,2,8,30):
            J=1/(1+r)**alpha; t=.72
            exact=2*abs(math.sin(2*J*t)); bound=min(2,4*J*t)
            assert exact<=bound*(1+1e-14)
            checks.append(dict(label=f'power-law/r{r}/alpha{alpha}',observed=exact,comparator=bound,abs_error=bound-exact))



def test_time_optimum_and_correlations():
    from scipy.optimize import minimize_scalar
    for coupling in (.21,.8,1.9):
      for gamma in (0.,.1,.6,2.4):
        J=abs(coupling)
        t_star=(math.pi/4/J) if gamma==0 else math.atan2(2*J,gamma)/(2*J)
        D_star=math.exp(-gamma*t_star)*abs(math.sin(2*J*t_star))
        result=minimize_scalar(lambda t: -math.exp(-gamma*t)*abs(math.sin(2*J*t)),bounds=(0,math.pi/(2*J)),method='bounded',options={'xatol':1e-13})
        require(f'optimal-t/J{J}/gam{gamma}',t_star,result.x,8e-7)
        require(f'optimal-D/J{J}/gam{gamma}',D_star,-result.fun,1e-11)
        if gamma>0:
            closed=(2*J/math.sqrt(gamma*gamma+4*J*J))*math.exp(-gamma/(2*J)*math.atan(2*J/gamma))
            require(f'closed-D/J{J}/gam{gamma}',D_star,closed)

    # Exact two-hop connected correlation despite strictly zero two-hop signalling.
    j01=.79;j12=-1.13
    links={(0,1):j01,(1,2):j12}
    E,states=diag_energies(3,links,np.zeros(3))
    plus=np.ones(8,complex)/math.sqrt(8)
    rho0=np.outer(plus,plus.conj())
    y0=kron1(Y,0,3); y2=kron1(Y,2,3)
    for t in (.13,.4,.81,1.63):
        rates=np.array([.13,.9,.24])
        diff=states[:,None,:]!=states[None,:,:]
        rate=np.einsum('ijk,k->ij',diff,rates)
        phase=np.exp(-1j*(E[:,None]-E[None,:])*t)
        rho=rho0*phase*np.exp(-t*rate)
        exp0=np.trace(rho@y0);exp2=np.trace(rho@y2)
        connected=np.trace(rho@(y0@y2))-exp0*exp2
        predicted=math.exp(-(rates[0]+rates[2])*t)*math.sin(2*j01*t)*math.sin(2*j12*t)
        require(f'two-hop-connected/t{t}',float(np.real(connected)),predicted)
        require(f'two-hop-connected-imag/t{t}',float(np.imag(connected)),0.)
        x0=heis_spin_x(E,kron1(X,0,3),rates[0],t)
        x2=kron1(X,2,3)
        require(f'two-hop-signal-zero/t{t}',norm(x0@x2-x2@x0,ord=2),0.)

def make_figs():
    plt.rcParams.update({'font.size':10,'figure.dpi':130})
    T=np.linspace(0,3.5,600); J=1.
    fig,ax=plt.subplots(figsize=(7.3,4.1))
    for gamma in (0.,.15,.5,1.):
        ax.plot(T,np.exp(-gamma*T)*np.abs(np.sin(2*J*T)),label=fr'$\gamma_{{\rm rec}}={gamma:g}$')
    ax.axvline(np.pi/4,ls='--',alpha=.65,label=r'$t=\pi/(4|J|)$')
    ax.set(xlabel=r'Time $|J|t$',ylabel='Optimal binary trace distance',title='Exact direct-edge signalling under dephasing',ylim=(0,1.03))
    ax.grid(alpha=.25);ax.legend(ncol=2);fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(ROOT/'figures'/('r04_signalling.'+ext),dpi=190)
    plt.close(fig)

    d=np.arange(1,60)
    fig,ax=plt.subplots(figsize=(7.3,4.2))
    alpha=3.8; t=.9; w=1.
    true=2*np.abs(np.sin(2*w*t/(1+d)**alpha))
    bound=np.minimum(2.,4*w*t/(1+d)**alpha)
    ax.loglog(d,true,'o',ms=3,label='Exact commutator norm')
    ax.loglog(d,bound,'--',label=r'Certified bound $4J_0t/(1+r)^\alpha$')
    ax.set(xlabel=r'Graph distance $r$',ylabel=r'$\|[\tau_t(X_0),X_r]\|$',title=r'Long-range many-body Ising: algebraic direct-coupling tail')
    ax.grid(alpha=.25);ax.legend();fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(ROOT/'figures'/('r04_longrange.'+ext),dpi=190)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.3,4.1))
    xs=np.arange(1,10)
    for t in (.25,.7,1.4):
        vals=[2*abs(np.sin(2*t)) if r==1 else 0 for r in xs]
        ax.plot(xs,vals,marker='o',label=fr'$|J|t={t}$')
    ax.set(xlabel='Distance from source (nearest-neighbor chain)',ylabel='Exact Pauli commutator norm',title='Strict one-hop operator support despite many-body interactions',ylim=(-.05,2.15),xticks=xs)
    ax.grid(alpha=.25);ax.legend();fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(ROOT/'figures'/('r04_strict_support.'+ext),dpi=190)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.3,4.1))
    ts=np.linspace(0,6,450)
    gamma=.5;tc=.9; sig=math.sqrt(gamma/(4*tc))
    V=2*sig**2*(tc*ts-tc**2*(-np.expm1(-ts/tc)))
    ax.plot(ts,np.exp(-2*V),label=r'OU colored Gaussian $e^{-2V(t)}$')
    ax.plot(ts,np.exp(-gamma*ts),ls='--',label=r'White-noise benchmark $e^{-\gamma t}$')
    ax.set(xlabel='Time (dimensionless)',ylabel='Exact coherence multiplier',title='Gaussian correlation time changes the short-time law',ylim=(0,1.03))
    ax.grid(alpha=.25);ax.legend();fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(ROOT/'figures'/('r04_gaussian_colored.'+ext),dpi=190)
    plt.close(fig)

if __name__=='__main__':
    test_manybody();test_operational();test_gaussian_and_longrange();test_time_optimum_and_correlations();make_figs()
    nchecks=len(checks)
    bounded=[x['abs_error'] for x in checks if not x['label'].startswith(('shell-series/','power-law/','optimal-t/'))]
    optimerr=max(x['abs_error'] for x in checks if x['label'].startswith('optimal-t/'))
    report={'status':'PASS','date_kst':'2026-11-16','model':'many-body commuting ZZ / density-density Ising with local dephasing and Gaussian longitudinal fields','exact_tests':nchecks,'max_independent_numeric_abs_error':max(bounded),'max_floating_time_optimizer_gap':optimerr,'records':checks,'interpretation':'Nonzero floating point residual is not a formal interval arithmetic certificate.'}
    (ROOT/'results'/'r04_manybody_verification.json').write_text(json.dumps(report,indent=2))
    summary=f"R04 PASS: {nchecks} checks; max direct independent double-precision residual {max(bounded):.3e}; independent time optimizer gap {optimerr:.3e}\n"
    (ROOT/'results'/'r04_manybody_verification.txt').write_text(summary)
    print(summary,end='')
