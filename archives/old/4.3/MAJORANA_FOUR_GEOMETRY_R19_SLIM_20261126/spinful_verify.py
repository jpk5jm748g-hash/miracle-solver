#!/usr/bin/env python3
"""R03 independent exact/class-D spinful lattice checks, end-lead scattering.

Units t=1 and hbar=1. Only theoretical tight-binding models are simulated.
Run: python spinful_verify.py
Requires: numpy, scipy, sympy, matplotlib.
"""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.linalg import eigh
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
SX=np.array([[0,1],[1,0]],dtype=complex)
SY=np.array([[0,-1j],[1j,0]],dtype=complex)
I2=np.eye(2,dtype=complex)


def bloch(k,t=1.,alpha=.6,delta=.4,mu=-1.,V=1.8):
    xi=-2*t*np.cos(k)-mu
    g=2*alpha*np.sin(k)
    h=xi*I2+g*SY+V*SX
    D=1j*delta*SY
    return np.block([[h,D],[-D.conj(),-h]])


def spinful_chain(L,t=1.,alpha=.6,delta=.4,mu=-1.,V=1.8, dmu=None):
    """Canonical (site, spin; e/h) spinful BdG with open boundary."""
    if dmu is None: dmu=np.zeros(L)
    dmu=np.asarray(dmu,dtype=float)
    assert dmu.shape==(L,)
    h=np.zeros((2*L,2*L),dtype=complex)
    D=np.zeros_like(h)
    bond=-t*I2-1j*alpha*SY
    for j in range(L):
        s=slice(2*j,2*j+2)
        h[s,s]=(-mu-dmu[j])*I2+V*SX
        D[s,s]=1j*delta*SY
        if j<L-1:
            sn=slice(2*(j+1),2*(j+1)+2)
            h[s,sn]=bond
            h[sn,s]=bond.conj().T
    assert np.max(abs(h-h.conj().T))<1e-13
    assert np.max(abs(D+D.T))<1e-13
    H=np.block([[h,D],[-D.conj(),-h.conj()]])
    return H


def positive_energies(H, n=4):
    m=H.shape[0]//2
    return eigh(H,eigvals_only=True,subset_by_index=(m,m+n-1),driver='evr',check_finite=False)


def pf4(A):
    return A[0,1]*A[2,3]-A[0,2]*A[1,3]+A[0,3]*A[1,2]


def exact_sturm_certificate():
    """Exact rational proof for E_gap > 19/100, no floating-point step."""
    x=sp.symbols('x',real=True)
    t=sp.Integer(1);alpha=sp.Rational(3,5)
    delta=sp.Rational(2,5);mu=-sp.Integer(1);V=sp.Rational(9,5)
    xi=-2*t*x-mu
    g2=4*alpha**2*(1-x*x)
    S=sp.expand(xi**2+delta**2+V**2+g2)
    D=sp.expand((xi**2+delta**2-V**2-g2)**2+4*delta**2*g2)
    r=sp.Rational(19,100)
    P=sp.factor(D-r**2*(2*S-r**2))
    expected=(2959360000*x**4-4352000000*x**3-2340403200*x**2+2844880000*x+1289165521)/sp.Integer(100000000)
    assert sp.cancel(P-expected)==0
    st=sp.sturm(P,x)
    endpoint_signs=[];variations=[]
    for endpoint in (-1,1):
        signs=['+' if term.subs(x,endpoint)>0 else '-' if term.subs(x,endpoint)<0 else '0' for term in st]
        assert '0' not in signs
        variations.append(sum(signs[i]!=signs[i-1] for i in range(1,len(signs))))
        endpoint_signs.append(''.join(signs))
    assert endpoint_signs==['+-+--','+--+-'],endpoint_signs
    assert variations==[3,3],variations
    assert P.subs(x,0)>0
    assert sp.factor(S.subs(x,sp.Rational(25,32)))==sp.Rational(1711,400)
    return {'rational_gap_lower_bound':'19/100',
            'sturm_signs_x_minus1':endpoint_signs[0],
            'sturm_signs_x_plus1':endpoint_signs[1],
            'sturm_variations':variations,
            'polynomial_coefficients_descending':[str(y) for y in sp.Poly(P,x).all_coeffs()],
            'P_at_zero':str(P.subs(x,0)),
            'S_global_min': '1711/400',
            'sturm_open_interval_root_count':0,
            'pass':True}


def exact_bloch_algebra():
    xi,g,V,d=sp.symbols('xi g V d',real=True)
    sx=sp.Matrix([[0,1],[1,0]]);sy=sp.Matrix([[0,-sp.I],[sp.I,0]])
    h=xi*sp.eye(2)+g*sy+V*sx
    D=sp.I*d*sy
    H=h.row_join(D).col_join((-D).row_join(-h))
    pred=(xi**2+d**2-V**2-g**2)**2+4*d**2*g**2
    assert sp.expand(H.det()-pred)==0
    T=sp.zeros(4)
    for j in range(2):T[j,j+2]=T[j+2,j]=1
    A=H.subs(g,0)*T
    assert A+A.T==sp.zeros(4)
    assert sp.factor((pf4(A))-(V**2-xi**2-d**2))==0
    assert sp.factor(sp.trace(H*H)/4-(xi**2+g**2+V**2+d**2))==0
    return {'determinant_exact_sum_squares':True,'TRIM_pfaffian_exact':True,
            'two_positive_energy_squared_sum_exact':True}


def scattering_matrix(H,E,sites=(0,-1),Gamma=.04):
    """Wide-band 2-contact normal-electron/hole scattering; 4 channels/lead.

    Channel order: (left e↑ e↓ h↑ h↓, right e↑ e↓ h↑ h↓).
    S=1-i W†[E-H+i/2 WW†]^-1 W (units where W†W=Gamma I).
    """
    L=H.shape[0]//4
    W=np.zeros((4*L,8),dtype=complex)
    for lead,j in enumerate(sites):
        j=j%L
        for sector in (0,1):
            for s in (0,1):
                i=sector*(2*L)+2*j+s
                channel=4*lead+2*sector+s
                W[i,channel]=np.sqrt(Gamma)
    # Finite-rank Woodbury reduction: only solve columns needed
    matrix=(E*np.eye(4*L)-H+0.5j*(W@W.conj().T))
    X=np.linalg.solve(matrix,W)
    return np.eye(8)-1j*W.conj().T@X


def conductance_matrix(S):
    G=np.zeros((2,2))
    for a in range(2):
        outs_e=[4*a,4*a+1]; outs_h=[4*a+2,4*a+3]
        for b in range(2):
            ins_e=[4*b,4*b+1]
            Ree=np.sum(abs(S[np.ix_(outs_e,ins_e)])**2)
            Rhe=np.sum(abs(S[np.ix_(outs_h,ins_e)])**2)
            G[a,b]=2*(a==b)-Ree+Rhe
    return G


def run():
    checks={}
    checks.update(exact_bloch_algebra());checks['sturm_gap']=exact_sturm_certificate()
    t,alpha,delta,mu=1.,.6,.4,-1.
    Vlo=np.sqrt((mu+2*t)**2+delta**2);Vhi=np.sqrt((mu-2*t)**2+delta**2)
    checks['exact_Vcritical_squared']=['29/25','229/25']
    checks['numerical_Vcritical']=[float(Vlo),float(Vhi)]
    C=np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])
    sample_ks=[0.,.1123,.78,1.55,2.9,np.pi]
    residuals=[]
    for k in sample_ks:
        H=bloch(k)
        residuals.append([float(np.max(abs(H-H.conj().T))),float(np.max(abs(C@H.conj()@C+bloch(-k))))])
    assert max(max(z) for z in residuals)<1e-12
    checks['bloch_hermiticity_phs_residuals']=residuals
    for V,tag,want in [(.6,'trivial_low',1),(1.8,'topological',-1),(3.7,'trivial_reentrant',1)]:
        pfs=[]
        for k in (0.,np.pi):
            H=bloch(k,V=V)
            A=H@C
            assert np.max(abs(A+A.T))<1e-12
            pfs.append(float(np.real(pf4(A))))
        expected=[V*V-delta*delta-(-2-mu)**2,V*V-delta*delta-(2-mu)**2]
        assert np.max(abs(np.array(pfs)-expected))<1e-12
        Q=int(np.sign(np.prod(pfs)))
        assert Q==want
        checks[tag]={'V':V,'Pf_k0_kpi':pfs,'class_D_Q':Q}
    L=48
    H=spinful_chain(L)
    m=H.shape[0]//2
    CL=np.block([[np.zeros((m,m)),np.eye(m)],[np.eye(m),np.zeros((m,m))]])
    checks['open_hermiticity_max']=float(np.max(abs(H-H.conj().T)))
    checks['open_PHS_max']=float(np.max(abs(CL@H.conj()@CL+H)))
    assert checks['open_hermiticity_max']<1e-12 and checks['open_PHS_max']<1e-12
    length_grid=np.array([16,24,32,40,48,56,64])
    E_by_V={}
    for V,tag in [(0.6,'trivial_low'),(1.8,'topological'),(3.7,'trivial_reentrant')]:
        arr=[]
        for LL in length_grid:
            energies=positive_energies(spinful_chain(int(LL),V=V),n=2)
            arr.append([float(energies[0]),float(energies[1])])
        E_by_V[tag]=arr
        checks[tag]['finite_L48_first_two_positive']=arr[4]
    fig,ax=plt.subplots(figsize=(7.5,3.65))
    for tag,label in [('trivial_low','Low-field trivial'),('topological','Nontrivial class D'),('trivial_reentrant','High-field reentrant trivial')]:
        ax.semilogy(length_grid,np.maximum(np.array(E_by_V[tag])[:,0],1e-14),'o-',label=label)
    ax.set_xlabel('Number of lattice sites L')
    ax.set_ylabel('Smallest positive BdG energy / t')
    ax.set_title('Spinful open nanowire: finite-size spectral comparison')
    ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(FIG/'spinful_open_comparison.pdf');plt.close(fig)
    # Independent Bloch energy formula, compare direct eigvalsh.
    ks=np.linspace(-np.pi,np.pi,2001)
    Eminus=[];Eplus=[];res=[]
    for k in ks:
        xi=-2*np.cos(k)-mu
        g=2*alpha*np.sin(k)
        S=xi*xi+g*g+1.8**2+delta**2
        Q=1.8**2*(xi*xi+delta**2)+xi*xi*g*g
        exact=np.sqrt(np.maximum(0,S-2*np.sqrt(Q)))
        exactplus=np.sqrt(S+2*np.sqrt(Q))
        ev=np.linalg.eigvalsh(bloch(k))
        Eminus.append(exact);Eplus.append(exactplus)
        res.append(max(abs(ev[2]-exact),abs(ev[3]-exactplus)))
    assert max(res)<1e-12
    checks['bloch_formula_max_abs_error']=float(max(res))
    checks['bloch_min_grid_Eminus']=float(min(Eminus))
    assert min(Eminus)>.19
    fig,ax=plt.subplots(figsize=(7.5,3.65))
    ax.plot(ks,Eminus,label=r'$E_-(k)$')
    ax.plot(ks,Eplus,label=r'$E_+(k)$')
    ax.axhline(.19,color='0.3',ls='--',label=r'Exact bound $E_g>19/100$')
    ax.set_xlabel('Momentum k');ax.set_ylabel('Positive excitation energy / t')
    ax.set_title('Spinful Bloch spectrum, nontrivial class D phase')
    ax.legend(fontsize=9);ax.grid(alpha=.2);fig.tight_layout()
    fig.savefig(FIG/'spinful_certified_bulk_gap.pdf');plt.close(fig)
    # Exact finite-sample Gaussian probability; deterministic operator estimate.
    Lp=64;sigma=1/40;radius=.10
    event_probability=float((norm.cdf(radius/sigma)-norm.cdf(-radius/sigma))**Lp)
    checks['gaussian_norm_probability_L64_sigma_1over40_r0p1']=event_probability
    checks['bulk_gap_after_bounded_mu_perturbation_lower']=.09
    rng=np.random.default_rng(20261116)
    maxima=[];eigslacks=[]
    for i in range(12):
        dmu=rng.normal(0,sigma,Lp)
        if np.max(abs(dmu))<=radius:
            h=spinful_chain(Lp,dmu=dmu)
            h0=spinful_chain(Lp)
            # Actual matrix norm of diagonal potential and Weyl spectral displacement.
            vnorm=np.linalg.norm(h-h0,ord=np.inf)
            assert abs(vnorm-np.max(abs(dmu)))<1e-12
            lam=positive_energies(h,2)
            lam0=positive_energies(h0,2)
            assert np.max(abs(lam-lam0))<=vnorm+1e-9
            eigslacks.append(float(vnorm-np.max(abs(lam-lam0))))
        maxima.append(float(np.max(abs(dmu))))
    checks['gaussian_samples']=12
    checks['gaussian_samples_meeting_r0p1']=int(sum(v<=radius for v in maxima))
    checks['gaussian_max_sampled_potential']=max(maxima)
    checks['gaussian_min_weyl_slack']=min(eigslacks) if eigslacks else None
    # Two-contact scattering at selected energies, conserving probability exactly.
    # Lead-space particle-hole symmetry: C_l S(E)^* C_l = S(-E).
    C4=np.block([[np.zeros((2,2)),np.eye(2)],
                 [np.eye(2),np.zeros((2,2))]])
    C8=np.block([[C4,np.zeros((4,4))],[np.zeros((4,4)),C4]])
    h_check=spinful_chain(24,V=1.8)
    Splus=scattering_matrix(h_check,0.137,Gamma=.06)
    Sminus=scattering_matrix(h_check,-.137,Gamma=.06)
    checks['scattering_PHS_residual']=float(np.max(abs(C8@Splus.conj()@C8-Sminus)))
    assert checks['scattering_PHS_residual']<1e-10
    trace={}
    for tag,V in [('trivial_low',.6),('topological',1.8)]:
        h=spinful_chain(24,V=V)
        G=[];uni=[]
        for E in np.linspace(-.35,.35,71):
            S=scattering_matrix(h,float(E),Gamma=.06)
            un=np.max(abs(S.conj().T@S-np.eye(8)))
            assert un<1e-9
            uni.append(float(un));G.append(conductance_matrix(S))
        trace[tag]=np.array(G)
        checks[tag]['two_contact_scattering_unitarity_max']=max(uni)
        checks[tag]['Gmatrix_zero_bias_units_e2_over_h']=trace[tag][35].tolist()
    Elist=np.linspace(-.35,.35,71)
    fig,axs=plt.subplots(2,1,figsize=(7.5,5.5),sharex=True)
    for tag,label,ls in [('trivial_low','Low-field trivial','--'),('topological','Class-D nontrivial','-')]:
        G=trace[tag]
        axs[0].plot(Elist,G[:,0,0],ls,label=label)
        axs[1].plot(Elist,G[:,0,1],ls,label=label)
    axs[0].set_ylabel(r'$G_{LL}/(e^2/h)$')
    axs[1].set_ylabel(r'$G_{LR}/(e^2/h)$')
    axs[1].set_xlabel('Lead bias energy eV / t')
    axs[0].set_title('Two-normal-lead wide-band scattering: model-specific diagnostics')
    axs[0].legend(fontsize=8)
    for a in axs:a.grid(alpha=.2)
    fig.tight_layout();fig.savefig(FIG/'spinful_two_contact_conductance.pdf');plt.close(fig)
    # Analytic helicity singlet overlap; exact spin inner products.
    for g in [.01,.33,1.2]:
        V=1.8;b=np.sqrt(V*V+g*g)
        u=np.linalg.eigh(V*SX+g*SY)[1][:,0]
        up=np.linalg.eigh(V*SX-g*SY)[1][:,0]
        val=abs(u.T@(1j*SY)@up)
        assert abs(val-abs(g)/b)<1e-12
    checks['helicity_intraband_pairing_magnitude_analytic']=True
    checks['run_status']='PASS (exact symbolic identities + rational Sturm + numerical BdG/PHS + unitary two-terminal scattering)'
    with open(ROOT/'spinful_verification_results.json','w') as f:json.dump(checks,f,indent=2,sort_keys=True)
    print(json.dumps(checks,indent=2,sort_keys=True))

if __name__=='__main__':run()
