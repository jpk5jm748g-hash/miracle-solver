#!/usr/bin/env python3
"""R3: exact matched Möbius port, rigorous small-disorder flux bounds.

Run: python src/r3_perfect_transport.py
Dependencies: numpy scipy matplotlib sympy (provided by R2 requirements).
All errors labeled numerical unless the algebraic SymPy test says exact.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import scipy.linalg as sla
from scipy.integrate import trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sympy as sp

BASE = Path(__file__).resolve().parents[1]
FIG = BASE / 'figures'; FIG.mkdir(parents=True, exist_ok=True)
RES = BASE / 'results'; RES.mkdir(parents=True, exist_ok=True)
P = np.array([[0.,1.],[1.,0.]])
I = np.eye(2)

def physical_scattering(q: float, L: int, swaps: tuple[int,...],
                        onsite: np.ndarray | None = None, kappa: float=1.0,
                        a: np.ndarray | None = None):
    """Exact outgoing-boundary-condition linear solve for two reciprocal chains.

    q in (0,pi), L device sites j=1..L; swaps at bonds 1..L-1.
    Bond 0 and bond L match identical perfect semi-infinite leads.
    onsite[j-1] is a real symmetric perturbation (units N/m).
    Returns reflection/transmission amplitude vectors in original physical ports.
    """
    assert 0 < q < np.pi and L >= 2
    assert set(swaps).issubset(set(range(1,L)))
    a = np.array([1.,0.], dtype=complex) if a is None else np.asarray(a, dtype=complex)
    assert abs(np.vdot(a,a).real-1)<1e-12
    onsite = np.zeros((L,2,2)) if onsite is None else np.asarray(onsite)
    assert onsite.shape == (L,2,2)
    assert np.max(np.abs(onsite-onsite.transpose(0,2,1)))<1e-12
    phase = np.exp(1j*q)
    A = np.zeros((2*L,2*L), dtype=complex)
    rhs = np.zeros(2*L, dtype=complex)
    for j in range(1,L+1):
        sl = slice(2*(j-1),2*j)
        A[sl,sl] = 2*kappa*np.cos(q)*I + onsite[j-1]
        if j in (1,L):
            A[sl,sl] -= kappa*phase*I
        if j < L:
            nextsl = slice(2*j,2*(j+1))
            W = P if j in swaps else I
            A[sl,nextsl] = -kappa*W.T
            A[nextsl,sl] = -kappa*W
    rhs[:2] = kappa*(1-phase**2)*a
    sol = sla.solve(A,rhs,check_finite=True)
    r = phase*sol[:2] - phase**2*a
    t = phase**(-L)*sol[-2:]
    Wprod = I.copy()
    for j in range(1,L):
        Wprod = (P if j in swaps else I) @ Wprod
    R = float(np.vdot(r,r).real)
    T = float(np.vdot(t,t).real)
    return dict(r=r,t=t,R=R,T=T, balance=T+R,
                expected=Wprod @ a)

def defect_bound(q:float,L:int,delta:float,kappa:float=1.) -> float:
    """Theorem: ||r|| <= L*delta/(2*kappa*sin(q)-L*delta)."""
    gamma=2*kappa*np.sin(q)
    assert L*delta<gamma
    return (L*delta/(gamma-L*delta))**2

def exact_sympy_port_test():
    """Exact rational Gaussian elimination at q=pi/2 and odd swaps."""
    L = 6
    k = sp.Rational(3,2)
    z = sp.I  # exp(i*pi/2)
    pp = sp.Matrix([[0,1],[1,0]])
    ii = sp.eye(2)
    twists = {2,3,5} # 3 swaps, net P
    A = sp.zeros(2*L)
    b = sp.zeros(2*L,1)
    for j in range(1,L+1):
        for a in range(2):
            A[2*(j-1)+a,2*(j-1)+a] = -k*z if j in (1,L) else 0
        if j < L:
            w = pp if j in twists else ii
            for a in range(2):
                for bb in range(2):
                    A[2*(j-1)+a, 2*j+bb] = -k*w[a,bb]
                    A[2*j+bb, 2*(j-1)+a] = -k*w[bb,a]
    b[0] = k*(1-z*z)
    x=A.inv()*b
    r=sp.simplify(z*x[0]-z*z)
    r1=sp.simplify(z*x[1])
    t=sp.simplify(z**(-L)*x[2*L-2:2*L,0])
    assert r==0 and r1==0 and t==sp.Matrix([0,1])
    return {"q": "pi/2", "kappa": str(k), "L": L,
            "swap_bonds": sorted(twists), "reflection": [str(r),str(r1)],
            "transmission": list(map(str,t)), "identity_exact": True}

def run():
    print('Starting exact SymPy test...')
    exact = exact_sympy_port_test()
    L=9; k=1.; swaps=(2,4,7)
    qs = np.linspace(np.pi/6,5*np.pi/6,161)
    z=np.random.default_rng(20261107)
    # Physically valid onsite ground-spring tolerances; diagonal, each <=delta.
    delta=0.0002
    site_delta=z.uniform(-delta,delta,(L,2))
    onsite=np.zeros((L,2,2))
    onsite[:,0,0]=site_delta[:,0]
    onsite[:,1,1]=site_delta[:,1]
    T0=[]; R0=[]; T1=[]; R1=[]; bnds=[]; err=[]; channel=[]
    for q in qs:
        ideal=physical_scattering(q,L,swaps,kappa=k)
        pert=physical_scattering(q,L,swaps,onsite,kappa=k)
        T0.append(ideal['T']);R0.append(ideal['R'])
        T1.append(pert['T']);R1.append(pert['R'])
        bnds.append(defect_bound(q,L,delta,k))
        err.append(max(abs(ideal['balance']-1),abs(pert['balance']-1),
                       np.linalg.norm(ideal['t']-ideal['expected'])))
        channel.append(np.linalg.norm(ideal['t']-ideal['expected']))
        assert pert['R'] <= bnds[-1]+1e-12
    T0=np.array(T0);R0=np.array(R0);T1=np.array(T1);R1=np.array(R1);bnds=np.array(bnds)
    assert max(err) < 5e-12 and np.min(T1)>0 and max(R0)<1e-24
    assert (T1+R1-1).max()<5e-12
    # Several non-isomorphic seam locations, identical exact 100% transmission.
    multi_swaps=[(),(1,),(1,3),(2,4,7),(1,2,3,4,5),(1,3,5,7)]
    multi_diagnostics=[]
    for sw in multi_swaps:
        for q in [np.pi/6,np.pi/3,np.pi/2,2*np.pi/3,5*np.pi/6]:
            res=physical_scattering(q,L,sw)
            assert res['R']<1e-24 and abs(res['T']-1)<5e-13
            assert np.linalg.norm(res['t']-res['expected'])<5e-13
            multi_diagnostics.append({"q_pi":float(q/np.pi),"swaps":list(sw),
                                      "T":res['T'],"R":res['R']})
    # Gaussian in the *energy-normalized incident mode* coordinate.
    q0=np.pi/2; sigma=0.15
    w=np.exp(-0.5*((qs-q0)/sigma)**2)
    Tg=float(trapezoid(w*T1,qs)/trapezoid(w,qs))
    Tog=float(trapezoid(w*T0,qs)/trapezoid(w,qs))
    Rg=float(trapezoid(w*R1,qs)/trapezoid(w,qs))
    assert abs(Tg+Rg-1)<1e-12
    # Bound in selected band on any sample whose support norm is <=delta.
    uniform_rbound = defect_bound(np.pi/6,L,delta,k)
    uniform_eta_bound=1-uniform_rbound
    assert np.min(T1)>=uniform_eta_bound-1e-12

    fig,(ax1,ax2)=plt.subplots(2,1,figsize=(7.5,6.5),sharex=True)
    ax1.plot(qs/np.pi,100*T0,label='exact matched twist',lw=2.0)
    ax1.plot(qs/np.pi,100*T1,label='sampled ground-spring errors',lw=1.4)
    ax1.axhline(100*uniform_eta_bound,color='grey',linestyle='--',
                label='uniform certified lower bound')
    ax1.set_ylim(100*uniform_eta_bound-0.00004,100.00002)
    from matplotlib.ticker import FormatStrFormatter
    ax1.yaxis.set_major_formatter(FormatStrFormatter('%.5f'))
    ax1.set_yticks([99.99960,99.99970,99.99980,99.99990,100.00000])
    ax1.set_ylabel('Transmitted incident power (%)')
    ax1.legend(loc='lower left',fontsize=8)
    ax1.grid(True,alpha=.3)
    ax2.semilogy(qs/np.pi,np.maximum(R0,1e-30),lw=1.4,label='perfect twist (roundoff floor)')
    ax2.semilogy(qs/np.pi,R1,lw=1.8,label='sampled ground-spring errors')
    ax2.semilogy(qs/np.pi,bnds,linestyle='--',label='rigorous upper bound')
    ax2.set_xlabel(r'$q/\pi$')
    ax2.set_ylabel('Reflected power fraction')
    ax2.grid(True,alpha=.3)
    ax2.legend(loc='upper center',fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG/'fig7_r3_perfect_scattering.pdf')
    plt.close(fig)

    fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10,3.5))
    jj=np.arange(0,L+2)
    seam=4
    # Physical graph: two noncrossed bonds at all j except the swapped seam.
    for j in range(L+1):
        if j==seam:
            ax1.plot([j,j+1],[1,0],lw=2.4,color='C2')
            ax1.plot([j,j+1],[0,1],lw=2.4,color='C3')
        else:
            ax1.plot([j,j+1],[1,1],lw=1.4,color='C0')
            ax1.plot([j,j+1],[0,0],lw=1.4,color='C1')
    ax1.scatter(jj,np.ones(len(jj)),s=16,c='C0',zorder=5)
    ax1.scatter(jj,np.zeros(len(jj)),s=16,c='C1',zorder=5)
    ax1.set_xlim(-.6,L+1.3);ax1.set_ylim(-.2,1.2)
    ax1.set_yticks([0,1],['channel 2','channel 1'])
    ax1.set_xlabel('Longitudinal cell index')
    ax1.set_title('Physical crossed positive springs')
    ax1.grid(alpha=.18)
    r=np.arange(0,9)
    ratio=.6/3.0
    zrad=np.zeros_like(r,dtype=float)
    zrad[::2]=(-ratio)**np.arange(5)
    zrad=zrad/np.linalg.norm(zrad)
    ax2.bar(r,zrad**2,alpha=.8)
    ax2.set_xlabel('Radial shell $r$')
    ax2.set_ylabel('Normalized modal intensity')
    ax2.set_title('R2 boundary mode, $t_1/t_2=1/5$')
    fig.tight_layout()
    fig.savefig(FIG/'fig8_r3_routing_radial.pdf')
    plt.close(fig)

    result={
      'date_kst':'2026-11-07', 'label':'R3 ideal lossless matched ports',
      'exact_sympy':exact,
      'design':{'device_sites':L,'kappa_N_per_m':k,'swap_bonds':list(swaps),
                'ground_stiffness_error_per_site_limit_N_per_m':delta,
                'actual_site_perturbations_N_per_m':site_delta.tolist(),
                'q_range_rad':[float(qs[0]),float(qs[-1])]},
      'ideal_min_T_double':float(np.min(T0)),
      'ideal_max_R_double':float(np.max(R0)),
      'ideal_max_transmission_vector_error_double':float(max(channel)),
      'max_energy_flux_balance_error_double':float(max(err)),
      'perturbed_min_T_double':float(np.min(T1)),
      'perturbed_max_R_double':float(np.max(R1)),
      'rigorous_perturbed_eta_lower_bound_exact_formula':
         '1-(L*delta/(2*kappa*sin(pi/6)-L*delta))**2',
      'rigorous_perturbed_eta_lower_bound_decimal_diagnostic':float(uniform_eta_bound),
      'gaussian_energy_packet_q0':q0,'gaussian_sigma':sigma,
      'gaussian_packet_ideal_eta_quadrature':Tog,
      'gaussian_packet_perturbed_eta_quadrature':Tg,
      'gaussian_packet_perturbed_R_quadrature':Rg,
      'seam_patterns_tested':len(multi_swaps),
      'seam_locations_diagnostics':multi_diagnostics,
      'verdict':{
        'ideal_matched_open_port_theorem':'CLOSED for specified discrete conservative model',
        'random_stiffness_error_exact_unity':'NOT CLAIMED',
        'continuum_3d_fem_coupled_port_unit_efficiency':'NOT CLOSED',
        'manufactured_device_efficiency':'NOT CLOSED'}}
    (RES/'r3_perfect_transport.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k in
          ['ideal_min_T_double','ideal_max_R_double',
           'perturbed_min_T_double','rigorous_perturbed_eta_lower_bound_decimal_diagnostic',
           'gaussian_packet_perturbed_eta_quadrature',
           'max_energy_flux_balance_error_double']},indent=2))
    return result

if __name__=='__main__':
    run()
