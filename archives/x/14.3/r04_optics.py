"""Independent high-precision planar Maxwell and photon-escape benchmark.
Synthetic index, not measured or fitted cryogenic YLF; no full-ring geometry solver.
"""
import mpmath as mp, json, sys
from pathlib import Path
mp.mp.dps=60
v=mp.mpf
pi=mp.pi; L=v('.005'); h=v('6.62607015e-34'); c=v('299792458'); qe=v('1.602176634e-19'); Ep=v('1.215')*qe
lam=h*c/Ep; k0=2*pi/lam; alpha=v('1.12')
def slab(nreal):
    n=v(nreal)+1j*alpha/(2*k0); k=k0*n; r0=(1-n)/(1+n); e2=mp.exp(2j*k*L); D=1-r0*r0*e2
    r=r0*(1-e2)/D; t=(1-r0*r0)*mp.exp(1j*k*L)/D
    A=(1+r0)/D; B=-r0*e2*A
    R=abs(r)**2; T=abs(t)**2
    kr=mp.re(k); ki=mp.im(k)
    Int=abs(A)**2*(-mp.expm1(-2*ki*L))/(2*ki)+abs(B)**2*mp.expm1(2*ki*L)/(2*ki)+2*mp.re(A*mp.conj(B)*mp.expm1(2j*kr*L)/(2j*kr))
    Abs=k0*mp.im(n*n)*Int
    assert R>=0 and T>=0 and Abs>0 and abs(1-R-T-Abs)<v('1e-50')
    d=mp.exp(-alpha*L); rmag=abs(r0); lo=abs(1-r0*r0)**2*d/(1+rmag*rmag*d)**2; hi=abs(1-r0*r0)**2*d/(1-rmag*rmag*d)**2
    assert lo<=T<=hi
    return {k:mp.nstr(x,18) for k,x in dict(n_real=v(nreal),R=R,T=T,A=Abs,energy_residual=abs(1-R-T-Abs),phase_uniform_T_lower=lo,phase_uniform_T_upper=hi,uncoated_single_interface_R=abs(r0)**2,ideal_lossless_AR_index=mp.sqrt(v(nreal)),ideal_AR_thickness_nm=lam/(4*mp.sqrt(v(nreal)))*10**9).items()}
# Photon energies normalized by pump photon energy; e_i = escape, r_i = renewal.
# Assumed example, not a measured material. Rate units normalized to baseline radiative rate.
Ehi=v(992)/972; Elo=v(992)/1000; rn=v('.001'); gh=v('.05'); gl=v('.95'); esc=v('.99'); renew=v('.005'); penalty=v('.005')
A=esc*(gh*Ehi+gl*Elo); B=rn+(gh+gl)*(1-renew); target=1+penalty
slope=esc*Ehi-target*(1-renew)
assert slope>0 and target*B>A
x=(target*B-A)/slope; factor=1+x/gh
assert abs((A+x*esc*Ehi)/(B+x*(1-renew))-target)<v('1e-55')
F=v(180); E180=(A+(F-1)*gh*esc*Ehi)/(B+(F-1)*gh*(1-renew))
# Radiative blackbody upper bound for ordinary passive far-field exchange.
sigma=v('5.670374419e-8'); area=v('.024')**2
Q=sigma*area*(v(100)**4-v('78.31')**4)
result=dict(environment=dict(python=sys.version,mpmath=mp.__version__,digits=mp.mp.dps),slab=dict(lambda_nm=mp.nstr(lam*10**9,18),alpha_m_inv=str(alpha),length_m=str(L),polarizations=[slab('1.45'),slab('1.47')]),purcell_example={k:mp.nstr(y,18) for k,y in dict(base_Eesc_over_Ep=A/B,target=target,minimum_total_high_channel_multiplier=factor, Eesc_over_Ep_at_multiplier_180=E180,eta_min_no_background=1/Ehi,eta_min_with_penalty=target/Ehi).items()},blackbody_payload_W=mp.nstr(Q,18),blackbody_area_m2=str(area),status='PASS high-precision analytic planar energy ledger and synthetic escape threshold; not a full cavity simulation')
Path('r04_optics.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
