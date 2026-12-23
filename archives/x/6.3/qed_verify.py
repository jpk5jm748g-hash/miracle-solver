#!/usr/bin/env python3
"""R01: exact rational helium certificate and finite-order hydrogenic benchmarks.
Requires sympy and mpmath; no external data downloads. Units documented in JSON.
The exact rational certificate is not a full QED error bound.
"""
import json, sys, math
import sympy as s
import mpmath as mp
from pathlib import Path

def helium(Z=2):
    a,b,c=s.symbols('a b c', nonnegative=True)
    u=b+c; S=2*a+b+c; r1=a+b; r2=a+c
    w=r1*r2*u; f=1+u/2; d=2*b*c*S # w*D
    def I(p):
        return sum(coef*s.factorial(i)*s.factorial(j)*s.factorial(k)/((4*Z)**(i+1)*(2*Z)**(j+k+2)) for (i,j,k),coef in s.Poly(s.expand(p),a,b,c).terms())
    N=I(w*f*f)
    q=I(f*(w/2+Z*d/2))/N
    # D^2 <= (2u/S) D, so w*D^2 <= 4bc*u.
    q2=I(w/4+Z*d/2+Z**2*b*c*u)/N
    E=-Z**2+q
    V=q2-q*q
    beta=-s.Rational(5,8)*Z**2
    assert V>=0 and E<beta
    L=E-V/(beta-E)
    # combine with the trivial lower bound and verify strict binding
    L=max(L,-s.Integer(Z)**2)
    assert L<=E and E<-s.Rational(Z**2,2)
    return {k:{'exact':str(v),'decimal':str(s.N(v,18))} for k,v in {'norm_scaled':N,'shift':q,'shift_square_upper':q2,'rayleigh_Ha':E,'variance_upper_Ha2':V,'excited_lower_Ha':beta,'ground_lower_Ha':L,'ground_upper_Ha':E,'uncorrelated_opt_Ha':-(s.Integer(Z)-s.Rational(5,16))**2,'ionization_lower_Ha':-s.Rational(Z**2,2)-E,'ionization_upper_Ha':-s.Rational(Z**2,2)-L}.items()}

def hydrogen(dps=60):
    with mp.workdps(dps):
        m=mp.mpf; alpha=m('0.0072973525643'); massratio=m('1836.152673426'); mu=massratio/(1+massratio)
        ryd=m('3289841960250000'); mc2h=2*ryd/alpha**2; hc_eVfm=m('197326980.4'); eVh=m('1.602176634e-19')/m('6.62607015e-34'); me_eV=mc2h/eVh
        radius=m('0.8406') # 2026 optical 2S-6P inferred radius; illustrative, not independent
        lnk={(1,0):m('2.984128556'),(2,0):m('2.811769893'),(2,1):m('-0.030016709'),(6,1):m('-0.008147204')}
        def binding(n,k,Z=1,red=1):
            g=Z*alpha; d=n-abs(k)+mp.sqrt(k*k-g*g); t=(g/d)**2
            return -red*mc2h*t/(mp.sqrt(1+t)*(1+mp.sqrt(1+t)))
        def low_recoil(n,k,Z=1):
            # first order in m/M, low-order all-orders-in-Zalpha recoil (not total recoil)
            b=binding(n,k,Z); return -b*(2+b/mc2h)/(2*massratio)
        def se(n,l,k,Z=1):
            g=Z*alpha; pref=alpha/mp.pi*g**4*mc2h*mu**3/n**3
            A=(m(4)/3*mp.log(1/(mu*g*g))+m(10)/9 if l==0 else -1/(2*m(k)*(2*l+1)))-m(4)/3*lnk[n,l]
            return pref*A
        def vp(n,l,Z=1):
            return -m(4)/15*alpha/mp.pi*(Z*alpha)**4*mc2h*mu**3/n**3 if l==0 else m(0)
        def fs(n,l,Z=1):
            return m(2)/3*(Z*alpha)**4*mc2h*mu**3*(radius*me_eV/hc_eVfm)**2/n**3 if l==0 else m(0)
        def uehling_1s(Z=1):
            g=Z*alpha; a=mu*g
            # transformed integral with x=1/t on [0,1]
            integrand=lambda x: mp.sqrt(1-x*x)*(1+x*x/2)*x/(1+a*x)**2
            return -2*alpha/(3*mp.pi)*g*a**3*mc2h*mp.quad(integrand,[0,1])
        def corr(n,l,k):return se(n,l,k)+vp(n,l)+fs(n,l)
        b12=binding(2,-1,red=mu)-binding(1,-1,red=mu)
        # first-order low-order recoil combined with infinite-mass Dirac. Do not sum with reduced-mass proxy.
        tr12=binding(2,-1)-binding(1,-1)+low_recoil(2,-1)-low_recoil(1,-1)
        lamb=corr(2,0,-1)-corr(2,1,1)
        pref2=alpha**5*mc2h*mu**3/(8*mp.pi)
        # CODATA mass factor in non-S A40 and selected O(alpha*(Zalpha)^5) terms.
        P_mass_delta=pref2*(-1/(6*mu)+m(1)/6)
        se50=pref2*alpha*mp.pi*(m(139)/32-2*mp.log(2))
        vp50=pref2*alpha*5*mp.pi/48
        lamb_next=lamb-P_mass_delta+se50+vp50
        d21=8*corr(2,0,-1)-corr(1,0,-1)
        # Uehling (NR 1S) analytic alternating remainder, k=0,...,N-1.
        a=mu*alpha; N=10
        moment=lambda k: (mp.beta(m(k+2)/2,m(3)/2)/2+mp.beta(m(k+4)/2,m(3)/2)/4)
        partial=sum((-1)**k*(k+1)*a**k*moment(k) for k in range(N))
        next_bound=(N+1)*a**N*moment(N)
        fac=-2*alpha**2*a**3*mc2h/(3*mp.pi)
        ueh_err=abs(fac)*next_bound
        assert abs(fac*partial-uehling_1s())<=ueh_err
        def tr26():
            return (binding(6,1,red=mu)+2*binding(6,-2,red=mu))/3-binding(2,-1,red=mu)+(corr(6,1,1)+2*corr(6,1,-2))/3-corr(2,0,-1)
        # Exact fixed input mathematical Dirac series truncation bound through x^3.
        x=alpha**2; c4=m(5)/128; tail=mc2h*c4*x**4/(1-x)
        val={'alpha':alpha,'m_over_reduced_mass':1/mu,'electron_rest_frequency_Hz':mc2h,'1S_fixed_nucleus_binding_eV':binding(1,-1)/eVh,'He_plus_1S_fixed_nucleus_binding_eV':binding(1,-1,2)/eVh,'1S_2S_reduced_mass_Dirac_proxy_Hz':b12,'1S_2S_first_order_low_recoil_Dirac_Hz':tr12,'1S_2S_proxy_plus_leading_QED_Hz':b12+corr(2,0,-1)-corr(1,0,-1),'1S_2S_measured_Hz':m('2466061413187035'),'2S_SE_MHz':se(2,0,-1)/1e6,'2P12_SE_MHz':se(2,1,1)/1e6,'2S_VP_leading_MHz':vp(2,0)/1e6,'2S_size_leading_MHz':fs(2,0)/1e6,'1S_VP_Uehling_NR_MHz':uehling_1s()/1e6,'1S_VP_leading_MHz':vp(1,0)/1e6,'1S_Lamb_leading_MHz':corr(1,0,-1)/1e6,'2S_2P12_Lamb_leading_MHz':lamb/1e6,'2S_2P12_A50_V50_plus_P_mass_MHz':lamb_next/1e6,'2S_SE_A50_MHz':se50/1e6,'2S_VP_V50_MHz':vp50/1e6,'2S_2P12_reference_CODATA2018_MHz':m('1057.8298'),'2S_2P12_selected_order_residual_MHz':m('1057.8298')-lamb_next/1e6,'1S_2S_D21_contact_cancelled_MHz':d21/1e6,'1S_Uehling_10term_math_tail_Hz':ueh_err,'2S_6P_proxy_plus_leading_kHz':tr26()/1e3,'2S_2P12_Dirac_splitting_Hz':binding(2,-1)-binding(2,1),'Dirac_1S_tail_after_x3_bound_Hz':tail,'2S_size_sensitivity_kHz_per_fm':2*fs(2,0)/radius/1e3,'2S_6P_centroid_reference_exp_kHz':m('730690248610.79'),'2S_6P_centroid_reference_SM_kHz':m('730690248610.79'),'2S_6P_combined_reference_sigma_kHz':mp.sqrt(m('.48')**2+m('.23')**2),'He_triplet_reference_delta_MHz':m('1152842742.7082')-m('1152842742.231'),'He_triplet_reference_sigma_MHz':mp.sqrt(m('.0055')**2+m('.0025')**2+m('.052')**2)}
        return {k:mp.nstr(v,32) for k,v in val.items()}

def main():
    a=hydrogen(50); b=hydrogen(80)
    # Numerical consistency only; not directed-rounding certification.
    assert a==b, [(k,a[k],b[k]) for k in a if a[k]!=b[k]]
    out={'helium_fixed_nucleus_nonrelativistic_exact':helium(), 'hydrogen_finite_order_decimal_not_full_error_bound':b,'precision_check':'50 vs 80 decimal working precision, 32 significant digits agree; constants and Bethe logs rounded', 'sources':'CODATA 2022; Parthey et al. 2011; Nature 2026 doi:10.1038/s41586-026-10124-3; Clausen et al. PRA 111 012817 (2025)'}
    text=json.dumps(out,indent=2)
    if len(sys.argv)>1: Path(sys.argv[1]).write_text(text+'\n')
    print(text)
if __name__=='__main__': main()
