#!/usr/bin/env python3
"""R20 exact interacting density/phonon identities and static screening obstruction.

Scope: R17's local Gaussian Holstein-Hubbard Hamiltonian. Its full density
susceptibility is used in exact Gaussian integration, without RPA or Wick.
The final finite-temperature no-gap corollary additionally uses the explicitly
stated projected Gor'kov equation, Z>=1 and a positive Coulomb Cooper form.
"""
from pathlib import Path
import json, math, sys, hashlib
import numpy as np
import mpmath as mp
from scipy.constants import Boltzmann, elementary_charge

BASE = Path(__file__).resolve().parent.parent
T = 300.0
TH = Boltzmann*T/elementary_charge
NU = 2*math.pi*TH
OM = 0.112
G = 0.055
SIG = 0.85
TX,TY,TZ = 0.042,0.027,0.024
UPAIR = 0.086


def gaussian_moments(precision=70, trunc=12):
    mp.mp.dps=precision
    sig=mp.mpf('0.85')
    R=trunc
    idx=list(range(-R,R+1))
    ew=[mp.exp(-mp.mpf(j*j)/(2*sig**2)) for j in idx]
    z=sum(ew); p=[v/z for v in ew]
    conv=[mp.mpf(0)]*(4*R+1)
    for a,pa in enumerate(p):
        for b,pb in enumerate(p):conv[a+b]+=pa*pb
    a0=sum(v*v for v in conv)
    a1=sum(conv[i]*conv[i+1] for i in range(len(conv)-1))
    s2=sum(v*v for v in p)**3
    s4=a0**3
    j4=(a0-a1)*a0*a0*mp.mpf('.093')
    # A rigorous (purely analytic) tail on the sum of discarded positive
    # unnormalized Gaussian weights, from increasing squared-index gaps.
    tail=2*mp.exp(-((R+1)**2)/(2*sig**2))/(1-mp.exp(-(2*R+3)/(2*sig**2)))
    th=mp.mpf(repr(TH)); nu=2*mp.pi*th
    gg=mp.mpf('.055');om=mp.mpf('.112')
    d1=2*om/(om**2+nu**2)
    bare=gg**2*s2/(2*om*th)
    dyn_upper=4*gg**4*d1**2*j4/(nu**2)
    dyn_norm=dyn_upper/(4*th)
    d0=2/om
    jreq=(1-bare-dyn_norm)*mp.pi**2*th/(gg**4*d0**2)
    # Coarse wholly profile-independent bound: |w_hat| <= 1.
    raw_unweighted=mp.mpf('.093')
    dyn_unweighted=4*gg**4*d1**2*raw_unweighted/(nu**2*4*th)
    jreq_unweighted=(1-bare-dyn_unweighted)*mp.pi**2*th/(gg**4*d0**2)
    # Exact Kubo-Mori/equal-time bound: for spinful onsite density 0<=n<=2,
    # the momentum-averaged full interacting susceptibility obeys
    # integral chi(q,iν) <= β var(n) <= β*nbar*(2-nbar) <= β.
    # This removes the normal-state-RPA polarization bound entirely.
    v_filling=mp.mpf('1.28')*(2-mp.mpf('1.28'))
    cstatic=gg**4*d0**2/(mp.pi**2*th**2)
    cdyn_simple=gg**4*d1**2/(4*th**2)
    lambda_uniform=bare+cstatic+cdyn_simple
    lambda_density=bare+(cstatic+cdyn_simple)*v_filling
    lambda_fsum=bare+cstatic*v_filling+dyn_norm
    lambda_twochannel=bare+2*cstatic+2*dyn_norm
    lambda_twochannel_fill=bare+2*cstatic*v_filling+2*dyn_norm
    res=dict(precision_digits=precision, gaussian_truncation_R=R,
        discarded_unnormalized_1D_weight_upper=mp.nstr(tail,16),
        max_characteristic_function_error_upper=mp.nstr(2*tail/z,16),
        theta=mp.nstr(th,17),nu1=mp.nstr(nu,17),
        normalized_gaussian_S2=mp.nstr(s2,25),
        fourth_form_factor_integral=mp.nstr(s4,25),
        alpha0=mp.nstr(a0,25),alpha1=mp.nstr(a1,25),
        fsum_gaussian_integrated_coefficient_J4_eV=mp.nstr(j4,25),
        bare_no_gap_Lambda=mp.nstr(bare,25),
        dynamic_nonneutral_c1_eV_upper=mp.nstr(dyn_upper,25),
        dynamic_gap_norm_upper=mp.nstr(dyn_norm,25),
        static_weighted_chi_required_lower_eV_inv=mp.nstr(jreq,25),
        gaussian_independent_dynamic_gap_norm_upper=mp.nstr(dyn_unweighted,25),
        coarser_static_chi_requirement=mp.nstr(jreq_unweighted,25),
        variance_cap_all_fillings='1', variance_cap_at_1p28=mp.nstr(v_filling,25),
        universal_static_gap_norm_coefficient_per_variance=mp.nstr(cstatic,25),
        universal_dynamic_gap_norm_coefficient_per_variance=mp.nstr(cdyn_simple,25),
        fully_interacting_response_no_gap_bound_all_fillings_no_fsum=mp.nstr(lambda_uniform,25),
        fully_interacting_response_no_gap_bound_at_fill_no_fsum=mp.nstr(lambda_density,25),
        fully_interacting_response_no_gap_bound_at_fill_with_fsum=mp.nstr(lambda_fsum,25),
        full_two_channel_with_arbitrary_cross_charge_feedback_bound=mp.nstr(lambda_twochannel,25),
        full_two_channel_at_original_fill_bound=mp.nstr(lambda_twochannel_fill,25))
    return res


def exact_dimer(nb, num=1):
    """Spin-up=spin-down=1 Hubbard dimer with ONE untruncated-in-limit
    quantum oscillator coupled to rho=(n_0-n_1)/sqrt(2).  ED convergence
    checks D=D0+g^2 D0^2 chi in an interacting non-Wick state.
    """
    states=[(a,b) for a in range(2) for b in range(2)]
    dimel=4
    Hf=np.zeros((dimel,dimel),float)
    for idx,(a,b) in enumerate(states):
        Hf[idx,idx]=UPAIR*(a==b)
        Hf[idx,states.index((1-a,b))]=-TX
        Hf[idx,states.index((a,1-b))]=-TX
    rho=np.diag([(int(a==0)+int(b==0)-int(a==1)-int(b==1))/math.sqrt(2) for a,b in states])
    b=np.zeros((nb,nb))
    for n in range(1,nb): b[n-1,n]=math.sqrt(n)
    Q=b+b.T
    H=np.kron(Hf,np.eye(nb))+np.kron(np.eye(dimel),np.diag(OM*(np.arange(nb)+.5)))+G*np.kron(rho,Q)
    e,v=np.linalg.eigh(H)
    thermal=np.exp(-(e-e.min())/TH);thermal/=thermal.sum()
    upper=np.triu_indices(len(e),k=1); j,k=upper
    gaps=e[k]-e[j]
    def chi(O,w):
        Od=v.T@O@v
        weight=(thermal[j]-thermal[k])*(abs(Od[j,k])**2)
        return float(np.sum(2*gaps*weight/(gaps*gaps+w*w)))
    elec_op=np.kron(rho,np.eye(nb));phonon_op=np.kron(np.eye(dimel),Q)
    ch1=chi(elec_op,NU)
    D0=2*OM/(OM*OM+NU*NU)
    Dcalc=chi(phonon_op,NU)
    Dpredict=D0+G*G*D0*D0*ch1
    # f-sum (thermal expectation of [[rho,H],rho]) and spectral bound
    B=v.T@elec_op@v
    fsum=float(np.sum(2*gaps*(thermal[j]-thermal[k])*(abs(B[j,k])**2)))
    full_data=dict(nb=nb,dim=dimel*nb,electron_density_chi=ch1,
        oscillator_D_full=Dcalc,oscillator_D_exact_identity=Dpredict,
        absolute_identity_residual=abs(Dcalc-Dpredict),
        fsum_exact=fsum, fsum_hopping_bound=8*TX,
        chi_frequency_moment=NU*NU*ch1)
    if fsum>8*TX+1e-12:raise AssertionError('double-commutator bound violated')
    if NU*NU*ch1>fsum+1e-12:raise AssertionError('Lehmann fsum violated')
    return full_data


def normal_static_check(N):
    """Normal free/Hartree reference only; not the superconducting chi."""
    sys.path.insert(0,str(BASE/'src'))
    from r19_screening_certificate import band, profile, polarizations
    xi,mu=band(N)
    w,wq=profile(N)
    chi=polarizations(N,1,xi)
    j=float(np.mean(wq*wq*chi[0]))
    return dict(N=N,mu_eV=float(mu),normal_weighted_static_chi=j,
                max_normal_chi=float(chi[0].max()),
                normal_q0_dynamic=float(abs(chi[1,0,0,0])))


def causal_nambu_random_test(trials=200, seed=2020):
    """Matrix Herglotz positivity: Im G(iω)^{-1} >= ωI for canonical
    spectral measures of a causal Nambu Green function. A numerical check
    supplements (but does not replace) the Cauchy-Schwarz proof.
    """
    rng=np.random.default_rng(seed)
    worst=1e10
    for iteration in range(trials):
        parts=[]
        for j in range(5):
            v=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
            parts.append(v@v.conj().T)
        tot=sum(parts); vals,vec=np.linalg.eigh(tot)
        invsqrt=(vec/np.sqrt(vals))@vec.conj().T
        parts=[invsqrt@p@invsqrt for p in parts]
        energies=np.linspace(-2,2,5)
        eta=float(rng.uniform(.05,1.7)); re=float(rng.normal(0,.3))
        z=re+1j*eta
        Gmat=sum(P/(z-E) for P,E in zip(parts,energies))
        B=np.linalg.inv(Gmat)
        M=(B-B.conj().T)/(2j)-eta*np.eye(2)
        worst=min(worst,float(np.linalg.eigvalsh(M).min()))
        if np.linalg.eigvalsh(M).min()< -1e-10:
            raise AssertionError("causal Nambu Herglotz inequality violated")
    return dict(trials=trials,min_certification_margin=worst)

def run():
    gaussian=gaussian_moments()
    ed=[exact_dimer(n) for n in (4,6,8,10,12,16)]
    assert ed[-1]['absolute_identity_residual']<1e-10
    normals=[normal_static_check(n) for n in (8,12,16)]
    causal=causal_nambu_random_test()
    necessary=float(gaussian['static_weighted_chi_required_lower_eV_inv'])
    ratio=necessary/normals[-1]['normal_weighted_static_chi']
    assert necessary>85 and ratio>800
    assert float(gaussian['dynamic_gap_norm_upper'])<9e-5
    assert normals[-1]['normal_weighted_static_chi']<0.11
    assert float(gaussian['fully_interacting_response_no_gap_bound_all_fillings_no_fsum']) < .58
    assert float(gaussian['fully_interacting_response_no_gap_bound_at_fill_with_fsum']) < .4271
    assert float(gaussian['full_two_channel_with_arbitrary_cross_charge_feedback_bound']) < .905
    result=dict(scope='Exact Gaussian oscillator identity and many-body density f-sum hold for every equilibrium state of the stated local density-coupled harmonic electron-ion Hamiltonian. The all-amplitude static susceptibility necessity additionally presumes the R18 projected gap equation with Z>=1 and PSD Cooper repulsion; no full superconducting phase is claimed.',
                gaussian=gaussian, causal_nambu_spectral_check=causal, exact_diagonalization=ed,
                normal_reference=normals,
                static_threshold_vs_normal_reference_ratio=ratio)
    (BASE/'results').mkdir(exist_ok=True)
    (BASE/'results/r20_exact_manybody.json').write_text(json.dumps(result,indent=2))
    print('R20 exact manybody PASS:', 'Lambda_dynamic=',gaussian['dynamic_gap_norm_upper'],
          'J_static_necessary=',gaussian['static_weighted_chi_required_lower_eV_inv'],
          'normal_16=',normals[-1]['normal_weighted_static_chi'],
          'universal_total=',gaussian['fully_interacting_response_no_gap_bound_all_fillings_no_fsum'],
          'fsum_total=',gaussian['fully_interacting_response_no_gap_bound_at_fill_with_fsum'],
          'two_channel=',gaussian['full_two_channel_with_arbitrary_cross_charge_feedback_bound'],
          'ED residual=',ed[-1]['absolute_identity_residual'],flush=True)
    return result

if __name__=='__main__':run()
