#!/usr/bin/env python3
"""R2 independent exact/analytic certificates for a weighted sign-twisted cycle.
No external fabrication measurements are used. Strength units: N/m.
Heat parameter beta is reciprocal stiffness, m/N.
"""
from __future__ import annotations
import json, math
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.sparse import coo_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lattice import Parameters, build, site

ROOT = Path(__file__).resolve().parents[1]

def cycle_matrix(kappa, sign=-1, potential=None, exact=False):
    """Twisted energy sum k_j |x_(j+1)-x_j|^2, x_N=sign*x_0."""
    n=len(kappa)
    if n < 3: raise ValueError('N>=3 required (simple cycle).')
    mat = sp.zeros(n) if exact else np.zeros((n,n), dtype=float)
    for j,k in enumerate(kappa):
        i=j; nxt=(j+1)%n; w=sign if j==n-1 else 1
        mat[i,i]+=k;mat[nxt,nxt]+=k
        mat[i,nxt]-=w*k;mat[nxt,i]-=w*k
    if potential is not None:
        for i,v in enumerate(potential):mat[i,i]+=v
    return mat

def rational_profile(n=12):
    # Integer-denominator fabrication design, independent of experiments.
    return [sp.Rational(3,10)+sp.Rational(2*j-(n-1),10000) for j in range(n)]

def exact_verification():
    data=[]
    for n in (3,4,5,6,8,12):
        kk=rational_profile(n)
        # Rational onsite perturbations also leave characteristic difference invariant.
        onsite=[sp.Rational((i*3)%7,100) for i in range(n)]
        a=cycle_matrix(kk,-1,exact=True)
        b=cycle_matrix(kk,+1,exact=True)
        ap=cycle_matrix(kk,-1,onsite,exact=True)
        bp=cycle_matrix(kk,+1,onsite,exact=True)
        product=sp.prod(kk)
        for z in (0,sp.Rational(1,3),sp.Rational(5,2)):
            assert (ap+z*sp.eye(n)).det(method='domain-ge')-(bp+z*sp.eye(n)).det(method='domain-ge')==4*product
            assert (a+z*sp.eye(n)).det(method='domain-ge')-(b+z*sp.eye(n)).det(method='domain-ge')==4*product
        inv=a.inv(method='DM')
        R=sum(1/k for k in kk)
        for i in range(n):
            assert inv[i,i]==R/4
            for j in range(n):
                R_ij=sum((1/kk[r] for r in range(min(i,j),max(i,j))),sp.S.Zero)
                assert inv[i,j]==(R-2*R_ij)/4
        assert sp.trace(inv)==n*R/4
        data.append({'N':n,'det_untwisted_at_zero':'0',
            'det_twisted':'%s'%sp.factor(4*product),
            'inverse_diagonal':'%s'%sp.factor(R/4),
            'inverse_trace':'%s'%sp.factor(n*R/4),
            'diagonal_onsite_test':'PASS',
            'exact_rational_shifts':["0", "1/3", "5/2"]})
    return data

def heterogeneous_full_graph(kappas):
    p=Parameters()
    mat,_,_=build(p, twisted=True)
    rows=[];cols=[];data=[]
    def add(a,b,delta):
        if abs(delta)<1e-15: return
        for i,j,v in ((a,a,delta),(b,b,delta),(a,b,-delta),(b,a,-delta)):
            rows.append(i);cols.append(j);data.append(v)
    for j,k in enumerate(kappas):
        delta=float(k)-p.klong
        for layer in (0,1):
            other=1-layer if j==p.N-1 else layer
            for r in range(2*p.R+2):
                for az in range(p.M if r<=2*p.R else 1):
                    a=site(p,j,layer,r,az)
                    b=site(p,(j+1)%p.N,other,r,az)
                    add(a,b,delta)
    correction=coo_matrix((data,(rows,cols)),shape=mat.shape).tocsr()
    return p,mat+correction

def exact_mode_heterogeneous(p,kappas):
    Q=cycle_matrix([float(k) for k in kappas],-1)
    ev,vec=np.linalg.eigh(Q)
    xx=vec[:,0]
    radial=np.array([(-p.rho)**h for h in range(p.R+1)],float)
    radial/=np.linalg.norm(radial)
    mode=np.zeros(p.dim,complex)
    azimuth=1
    for j in range(p.N):
        for channel in (0,1):
            sign=1 if channel==0 else -1
            for a in range(p.M):
                angle=np.exp(2j*np.pi*azimuth*a/p.M)/np.sqrt(p.M)
                for h,z in enumerate(radial):
                    mode[site(p,j,channel,2*h,a)]=xx[j]*sign/np.sqrt(2)*angle*z
    lam=float(p.K+4*p.kth*np.sin(np.pi*azimuth/p.M)**2+2*p.kp+ev[0])
    return mode,lam,float(ev[0])

def bessel_uniform(beta,kappa=0.3,n=12,terms=14):
    from scipy.special import iv
    return 4*n*np.exp(-2*beta*kappa)*sum(iv((2*h+1)*n,2*beta*kappa) for h in range(terms))

def experiment():
    n=12
    rat=rational_profile(n)
    kn=np.array([float(k) for k in rat])
    Lminus=cycle_matrix(kn,-1)
    Lplus=cycle_matrix(kn,+1)
    eigen=np.linalg.eigvalsh(Lminus)
    harmonic=4/(n*np.sum(1/kn))
    pointwise=4*float(min(kn))*np.sin(np.pi/(2*n))**2
    measured_small=float(eigen[0])
    assert measured_small>=max(harmonic,pointwise)-1e-12
    betas=np.linspace(0.2,32,160)
    defect=np.array([np.trace(expm(-beta*Lplus))-np.trace(expm(-beta*Lminus)) for beta in betas])
    bessel=np.array([bessel_uniform(beta) for beta in betas])
    exactdiff_rational=sp.factor(4*sp.prod(rat))
    exactdiff=float(exactdiff_rational)
    assert np.min(defect)>-2e-13
    beta_check=12
    actual=float(np.trace(expm(-beta_check*Lplus))-np.trace(expm(-beta_check*Lminus)))
    lower=float(4*n*beta_check**n/math.factorial(n)*np.prod(kn)*np.exp(-2*max(kn)*beta_check))
    assert actual>=lower, (actual,lower)
    p,H=heterogeneous_full_graph(rat)
    psi,lam,small=exact_mode_heterogeneous(p,rat)
    resid=float(np.linalg.norm(H@psi-lam*psi))
    assert abs(np.linalg.norm(psi)-1)<2e-12
    assert resid<1e-11, ('heterogeneous exact edge lifting failure',resid)
    Bnew=4*p.kth+4*max(kn)+2*p.kp
    margin=p.t2-p.t1-Bnew-2*p.tc*np.sqrt(p.M)
    assert margin>0.709
    # Gaussian covariance may correlate links, but each marginal variance<=s^2.
    s=2e-4; tau=0.7; radius=0.001
    event_p=1-2*n*np.exp(-radius**2/(2*s*s))
    assert event_p>0.9999
    gaussian_global_gap=p.t2-p.t1-(4*p.kth+4*(p.klong+radius)+2*p.kp)-2*p.tc*np.sqrt(p.M)
    assert gaussian_global_gap>0.709
    grng=np.random.default_rng(191)
    cycle=cycle_matrix([1]*n,+1)
    xi=s*expm(-tau*cycle/2)@grng.standard_normal(n)
    draw=0.30+xi
    assert np.all(draw>0)
    x=np.arange(n)
    fig,axs=plt.subplots(1,2,figsize=(10.9,3.9))
    axs[0].plot(betas,defect,label='Heterogeneous positive bonds',lw=2)
    axs[0].plot(betas,bessel,'--',label='Uniform bonds (Bessel identity)',lw=1.7)
    axs[0].set(xlabel=r'Spectral heat parameter $\beta$ (m/N)',ylabel=r'$\mathrm{Tr}(e^{-\beta L_+})-\mathrm{Tr}(e^{-\beta L_-})$',title='Winding-sensitive heat-trace defect')
    axs[0].grid(alpha=.2);axs[0].legend(fontsize=8)
    G=np.linalg.inv(Lminus)
    im=axs[1].imshow(G,origin='lower',cmap='coolwarm')
    axs[1].set(xlabel='Vertex j',ylabel='Vertex i',title='Exact antiperiodic Green matrix')
    fig.colorbar(im,ax=axs[1],fraction=.045,pad=.05,label='Static compliance (m/N)')
    fig.tight_layout()
    fig.savefig(ROOT/'figures'/'fig5_r2_holonomy.pdf',bbox_inches='tight')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.3,3.7))
    ax.plot(x,kn,'o-',label='Deterministic rational bonds')
    ax.plot(x,draw,'s--',label='Seeded heat-correlated Gaussian draw')
    ax.axhline(.301,ls=':',color='0.4',label=r'Gaussian event upper $\kappa_0+a$')
    ax.axhline(.299,ls=':',color='0.4')
    ax.set(xlabel='Longitudinal edge index',ylabel='Spring stiffness (N/m)',title='Constructed tolerances (not experimental measurements)')
    ax.grid(alpha=.2); ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(ROOT/'figures'/'fig6_r2_gaussian.pdf',bbox_inches='tight');plt.close(fig)
    return {
        'N':n,'kappa_profile':[str(k) for k in rat],
        'heterogeneous_det_difference_exact_rational':str(exactdiff_rational),
        'det_difference_approx_N_per_m_power_N':exactdiff,
        'lambda_min_odd_N_per_m':measured_small,
        'harmonic_lower_N_per_m':harmonic,'min_bond_Poincare_lower_N_per_m':pointwise,
        'heat_beta_reciprocal_stiffness':beta_check,
        'heat_trace_defect_floating':actual,'walk_based_strict_lower':lower,
        'full_heterogeneous_graph_dimension':p.dim,
        'exact_edge_lift_residual_N_per_m':resid,
        'exact_edge_lift_lambda_N_per_m':lam,
        'global_gap_lower_heterogeneous_N_per_m':margin,
        'gaussian_sigma_N_per_m':s,'gaussian_tau':tau,
        'gaussian_event_radius_N_per_m':radius,
        'gaussian_event_probability_lower':event_p,
        'gaussian_event_global_gap_lower_N_per_m':gaussian_global_gap,
        'gaussian_seed':191,'sample_max_abs_gaussian_error_N_per_m':float(max(abs(xi))),
        'sample_within_event':bool(np.max(abs(xi))<=radius)
    }

def strict_rational_inequalities():
    """Pure rational certificates; no floating-point comparisons used."""
    n=12
    kk=rational_profile(n)
    beta=sp.Integer(12)
    x=2*max(kk)*beta
    # Odd-degree Taylor polynomial of exp(-x) is a rigorous lower bound,
    # because the next Taylor remainder (even derivative) is positive.
    e_lower=sum(((-x)**r/sp.factorial(r) for r in range(40)),sp.S.Zero)
    heat_lower=sp.Rational(4*n,sp.factorial(n))*sp.prod(kk)*beta**n*e_lower
    assert e_lower>0
    assert heat_lower>sp.Rational(3452509,10**10)
    # Positive-term Taylor polynomial provides a rational lower bound for exp(25/2).
    e_plus_lower=sum((sp.Rational(25,2)**r/sp.factorial(r) for r in range(19)),sp.S.Zero)
    assert e_plus_lower>240000
    # 0.7092 < 2.4 - (0.16+4*0.3011+0.1) - 2*sqrt(8)/25.
    assert sp.Rational(283,100)**2>8
    a=sp.Rational(12,5)-sp.Rational(14644,10000)-2*sp.Rational(283,100)/25
    assert a==sp.Rational(7092,10000)
    return {
        'heat_trace_strict_lower_gt':'0.0003452509',
        'heat_trace_lower_via_odd_taylor_order':39,
        'heat_trace_exp_argument_exact':str(x),
        'heat_trace_rational_certified_lower':str(sp.factor(heat_lower)),
        'probability_lower_gt':'0.9999',
        'probability_cert_exp_positive_series_last_term_index':18,
        'global_gap_gt_N_per_m':'0.7092',
        'square_root_upper_rational':'283/100'
    }

def main():
    (ROOT/'results').mkdir(exist_ok=True)
    results={'exact_symbolic_tests':exact_verification(),'strict_rational_inequalities':strict_rational_inequalities(),'heterogeneous':experiment()}
    (ROOT/'results'/'r2_holonomy.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
    print('PASS exact determinant, Green function, heat-trace and full graph lift')
    for k,v in results['heterogeneous'].items():
        if k!='kappa_profile': print(k,v)
if __name__=='__main__':main()
