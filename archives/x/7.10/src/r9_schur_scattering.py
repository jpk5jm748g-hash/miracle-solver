#!/usr/bin/env python3
"""R9: exact two-port Schur dressing with full-vector curved-torus 3D FEM.

The analytic inequalities use only positivity C_± >= 8 I, ||b||=1/10,
so are also valid for smooth solid-torus continua with the same hypotheses.
The 3D tetrahedral approximation is numerical only; it is not an a posteriori
continuum FEM error enclosure. No measured device or direct-through-torus
transport is claimed. The physical port-to-port path includes a cross spring.
"""
from __future__ import annotations
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from r5_curved_solid_torus import assemble

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'; FIGS=ROOT/'figures'
P=np.array([[0,1],[1,0]],dtype=float)
Q=np.array([[1,1],[1,-1]],dtype=float)/np.sqrt(2)

def s_from_delta(a,b):
    # unit-flux incoming/outgoing 2-port scattering, |S a|^2=|a|^2
    d=np.diag([a+1j,b+1j])
    return Q@(np.eye(2)-2j*np.linalg.inv(d))@Q.T

def eta_exact(eplus,eminus):
    ap=-1+eplus; am=1+eminus
    return (ap-am)**2/((ap*ap+1)*(am*am+1))

def rational_cert():
    eps=Fraction(1,600)
    # For e_sigma=-s_sigma, s_sigma in [0,eps],
    # numerator |sminus-splus+splus*sminus| <=eps+eps^2,
    # denominators >= 2*(1+(1-eps)^2).
    loss=(eps+eps*eps)**2/(2*(1+(1-eps)**2))
    eta=1-loss
    assert loss == Fraction(361201,517536720000)
    assert eta == Fraction(517536358799,517536720000)
    # 1% two-independent parity detunings, exactly rational nonasymptotic bound
    de=Fraction(1,100)
    lower=1-((2*de+de*de)/(1+(1-de)**2))**2
    assert lower==Fraction(392039200,392079601)
    # Common detuning quartic identity with epsilon=1/10
    common=Fraction(4,1)/(4+Fraction(1,10)**4)
    assert common==Fraction(40000,40001)
    # Whole elastodynamic resolvent at the *tuned* point, including every
    # curved 3D hidden mode: sqrt(2) > 1414/1000 yields m_star < 7/8.
    m_rational_upper=Fraction(7,8)
    sqrt2_lower=Fraction(1414,1000)
    m_formula_upper=(1+Fraction(1,3600))/sqrt2_lower +Fraction(1,6)
    assert Fraction(1414,1000)**2 < 2
    assert m_formula_upper<m_rational_upper
    v=Fraction(1,10000)
    scattering_difference=2*m_rational_upper*m_rational_upper*v/(1-m_rational_upper*v)
    assert scattering_difference==Fraction(49,319972)
    probability_bound='1-24 exp(-25/2) > 0.9999'
    return {'full_resolvent_norm_bound':'< 7/8',
            'arbitrary_selfadjoint_perturbation_norm_bound':'1/10000',
            'scattering_operator_change_bound_exact':str(scattering_difference),
            'arbitrary_perturbation_swap_eta_lower_exact':str((1-scattering_difference)**2),
            'gaussian_12_event_probability_lower':probability_bound,
            'epsilon_exact':str(eps),'3d_spectral_bound':'0 <= s_+,s_- <= 1/600',
            'untuned_loss_fraction':str(loss),'untuned_eta_lower_fraction':str(eta),
            'untuned_eta_lower_decimal':float(eta),
            'independent_1_percent_eta_lower_fraction':str(lower),
            'common_10_percent_eta_exact_fraction':str(common)}

def run():
    from scipy.sparse import csr_matrix
    Kp,M,meta=assemble(12,8,+1)
    Km,M2,_=assemble(12,8,-1)
    # Consistent 3D FEM mass matrices also carry the seam holonomy.
    # Consequently even/odd *mass forms* differ at the crossed seam.
    n=Kp.shape[0]
    assert n==324
    # A positive local anchoring patch: g_j>=0 at a few vector components,
    # coupling energy sum_j g_j |q-u_j|^2 /2 (positive Hooke springs).
    ii=10
    col=M.getcol(ii).toarray().ravel()
    mass_ii=float(M[ii,ii]); beta=.1
    g0=col/np.sqrt(mass_ii)
    # Enforce the same rigorous norm cap in both parity mass Hilbert spaces.
    from scipy.sparse.linalg import spsolve as _solve
    bnorm0=max(np.sqrt(float(g0@_solve(M,g0))),
               np.sqrt(float(g0@_solve(M2,g0))))
    g=beta*g0/bnorm0
    assert min(g)>-1e-15
    g=np.maximum(0,g)
    G=float(np.sum(g))
    assert 0<G<1
    # D_bath = (K/1e6 + (8-2) M + diag(g)), actual z0=2 in normalized
    # squared-frequency units. K± encode ordinary/twisted gluing in full 3D.
    Dp=Kp/1e6+6*M+diags(g,format='csr')
    Dm=Km/1e6+6*M2+diags(g,format='csr')
    x_p=spsolve(Dp,g);x_m=spsolve(Dm,g)
    sp=float(g@x_p);sm=float(g@x_m)
    eps=1/600
    assert 0<=sp<=eps*(1+1e-9)
    assert 0<=sm<=eps*(1+1e-9)
    # Static ground and real positive cross-channel spring: exact calibration.
    z0=2.;kground=z0-1+sp-G; kcross=1+(sm-sp)/2
    assert kground>0 and kcross>0
    # Parity core levels after local anchor springs:
    kp=kground+G
    km=kground+G+2*kcross
    ep=kp-z0-sp+1;em=km-z0-sm-1
    assert abs(ep)<1e-13 and abs(em)<1e-13
    S=s_from_delta(-1+ep,1+em)
    err_s=float(np.linalg.norm(S-1j*P,ord=2))
    assert err_s<2e-13
    # An independent solve of the FULL 650-degree-of-freedom dynamic system,
    # including the 324+324 curved 3D vector displacements, without Schur
    # elimination.  These are two exact parity blocks of a single 650x650
    # physical-channel system; only final two-port basis conversion uses Q.
    from scipy.sparse import bmat,csr_matrix
    def full_direct_block(kval,db):
        A=bmat([[csr_matrix(np.array([[kval-z0+1j]],dtype=complex)),
                 -csr_matrix(g.reshape(1,-1))],
                [-csr_matrix(g.reshape(-1,1)),db]],format='csr')
        rhs=np.zeros(n+1,dtype=complex); rhs[0]=1
        sol=spsolve(A,rhs)
        residual=np.linalg.norm(A@sol-rhs)/(1+np.linalg.norm(rhs))
        return 1-2j*sol[0],float(residual)
    Sdirp,drp=full_direct_block(kp,Dp)
    Sdirm,drm=full_direct_block(km,Dm)
    Sdirect=Q@np.diag([Sdirp,Sdirm])@Q.T
    direct_difference=float(np.linalg.norm(S-Sdirect,2))
    assert direct_difference<2e-12 and max(drp,drm)<1e-12
    # Completely separate untuned positive-spring device: kground=1-G, kcross=1
    # Self energy enters exactly through the full 3D toroidal elasticity.
    Sun=s_from_delta(-1-sp,1-sm)
    eta_un=float(abs(Sun[1,0])**2)
    rat=rational_cert()
    assert eta_un>=rat['untuned_eta_lower_decimal']-1e-14
    # Direct FEM full elastic-response check with incident wave at port 1
    a=np.array([1.,0.],dtype=complex)
    a_par=Q.T@a
    q_par=np.array([a_par[0]/(-1+1j),a_par[1]/(1+1j)])
    u_p=x_p*q_par[0];u_m=x_m*q_par[1]
    rp=np.linalg.norm(Dp@u_p-g*q_par[0])/(1+np.linalg.norm(g*q_par[0]))
    rm=np.linalg.norm(Dm@u_m-g*q_par[1])/(1+np.linalg.norm(g*q_par[1]))
    rport1=abs((kp-z0+1j)*q_par[0]-g@u_p-a_par[0])
    rport2=abs((km-z0+1j)*q_par[1]-g@u_m-a_par[1])
    assert max(rp,rm,rport1,rport2)<1e-11
    # Exactly 2x2 effective port scattering and energy conservation.
    unitarity=float(np.linalg.norm(S.conj().T@S-np.eye(2)))
    assert unitarity<1e-12
    # In common detuning the exact loss is quartic, in independent errors quadratic.
    for e in [-.2,-.1,-.01,0,.01,.1,.2]:
        observed=abs(s_from_delta(-1+e,1+e)[1,0])**2
        assert abs(observed-4/(4+e**4))<1e-14
    # Breaking exchange symmetry by unequal positive port grounds; exact
    # resolvent difference estimate for a core-only self-adjoint perturbation.
    v=.01
    # Effective port D=(Hcore - z0 - selfenergy) + iI in physical basis.
    hcal=Q@np.diag([-1,1])@Q.T
    Db=hcal+np.diag([v,-v])+1j*np.eye(2)
    Sb=np.eye(2)-2j*np.linalg.inv(Db)
    assert np.linalg.norm(Sb.conj().T@Sb-np.eye(2))<1e-12
    # ||D0^-1||=1/sqrt(2); ||V||=v, hence deltaS<=v/(1-v/sqrt(2)).
    perturb_bound=v/(1-v/np.sqrt(2))
    observed_diff=float(np.linalg.norm(Sb-S,2))
    assert observed_diff<perturb_bound*(1+1e-10)
    out={'scope':'R9 paired curved-polyhedral 3D full-vector Hooke baths + positive local anchor springs + two-point cross spring and ideal flux-normalized matched ports; not a single-body measured torus',
         'unit':'normalized squared-angular-frequency / normalized port admittance',
         'single_body_vector_dof':int(n),'paired_hidden_vector_dof':int(2*n),
         'full_closed_and_port_dof':int(2*n+2),
         'tetrahedra_per_3d_body':int(meta['tetrahedra']),
         'positive_spring_patch_nodes':int(np.sum(g>1e-12)),
         'g_sum_G':G,'positive_port_ground_tuned':kground,
         'positive_port_cross_spring_tuned':kcross,
         'self_energy_even':sp,'self_energy_odd':sm,
         'bound_exact_s_parity':'0 <= s_even,s_odd <= 1/600 independent of any FEM eigenvalue',
         'actual_even_odd_are_different':bool(abs(sp-sm)>1e-13),
         'tuned_S_real':S.real.tolist(),'tuned_S_imag':S.imag.tolist(),
         'tuned_error_from_i_swap_operator_norm':err_s,
         'direct_650dof_scattering_discrepancy_norm':direct_difference,
         'direct_650dof_linear_residual_max':max(drp,drm),
         'tuned_eta':float(abs(S[1,0])**2),
         'untuned_eta':eta_un,
         'untuned_exact_continuum_valid_eta_lower':rat['untuned_eta_lower_decimal'],
         'fem_full_hidden_residual_plus':float(rp),'fem_full_hidden_residual_minus':float(rm),
         'fem_port_residual_max':float(max(rport1,rport2)),
         'unitarity_residual':unitarity,
         'broken_parity_ground_shift':v,'broken_actual_S_change_norm':observed_diff,
         'broken_general_resolvent_S_change_upper':float(perturb_bound),
         'continuum_fem_error_certified':False,
         'physical_direct_cross_spring_present':True}
    RESULTS.mkdir(exist_ok=True); FIGS.mkdir(exist_ok=True)
    (RESULTS/'r9_curved_schur_scattering.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    (RESULTS/'r9_rational_certificate.json').write_text(json.dumps(rat,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    er=np.linspace(-.4,.4,401)
    ec=4/(4+er**4)
    fig,ax=plt.subplots(figsize=(6.9,3.4))
    ax.plot(er,1-ec,label='Correlated parity detuning: exact quartic loss')
    ax.plot(er,er**2/4,ls='--',label=r'$e^2/4$ (quadratic comparison, not a bound)')
    ax.set(xlabel='Common normalized detuning $e$',ylabel='Swapped-port power loss',title='R9: exact quartic suppression')
    ax.legend(fontsize=8);ax.grid(alpha=.25); fig.tight_layout()
    fig.savefig(FIGS/'fig18_r9_quartic_detuning.pdf');plt.close(fig)
    # Curved finite-element self energy + exact versus untuned unitary scattering.
    fig,ax=plt.subplots(1,2,figsize=(8.5,3.2))
    ax[0].bar(['Even +','Odd -'],[sp,sm])
    ax[0].axhline(1/600,ls='--',lw=1,label='Mesh-independent $1/600$ bound')
    ax[0].set(ylabel=r'3D torus self-energy $s_\sigma$',title='Twisted 3D FEM internal modes');ax[0].legend(fontsize=7)
    ax[1].bar(['Tuned','Untuned'],[float(abs(S[1,0])**2),eta_un])
    ax[1].axhline(rat['untuned_eta_lower_decimal'],ls='--',lw=1,label='Analytic continuum-valid lower bound')
    ax[1].set(ylabel='Swap efficiency',title='Matched 2-port scattering',ylim=(rat['untuned_eta_lower_decimal']-5e-8,1+1e-8))
    ax[1].ticklabel_format(axis='y',style='plain',useOffset=False);ax[1].legend(fontsize=7)
    fig.tight_layout();fig.savefig(FIGS/'fig19_r9_curved_schur.pdf');plt.close(fig)
    return out

if __name__=='__main__':
    print(json.dumps(run(),indent=2,ensure_ascii=False))
