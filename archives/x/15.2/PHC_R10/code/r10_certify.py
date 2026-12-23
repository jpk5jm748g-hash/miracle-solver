#!/usr/bin/env python3
"""R10 rational interval audit, plus recovered RCWA metadata. No material fit.
Reuse only the side-effect-free definitions in R9's rational interval source.
No external solver is invoked locally. No previous result file is rewritten.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,isqrt
import ast,json,hashlib,zipfile,platform
ROOT=Path(__file__).resolve().parents[1]
source=ast.parse((ROOT/'code/r9_certify.py').read_text())
names={'I','atan_bound','root_interval','exp_pos'}
module=ast.Module(body=[x for x in source.body if isinstance(x,(ast.FunctionDef,ast.ClassDef)) and x.name in names],type_ignores=[])
exec(compile(module,'r9_certify_definitions','exec'))
PI=16*atan_bound(F(1,5))-4*atan_bound(F(1,239))
# Strictly rational exact reference constants.
e=F('1.602176634e-19'); NA=F('6.02214076e23'); Far=e*NA
Vt=F('1.380649e-23')*F('298.15')/e
Erev=F(237130)/(2*Far)
Vph=F('6.62607015e-34')*299792458/(F('520.9e-9')*e)
f=F('.9'); ja=F('.01');jc=F('.1');ra=F('.0007');J0=F('1e-12')
A=F('0.03449588166991676'); p=F('.3'); beta=p*A
# Positive interval formulas.
def H(J):
    J=I(J); a=J/(2*ja);b=J/(2*jc)
    return exp_pos((Erev+ra*J)/(2*Vt))*(a+root_interval(1+a*a))*(b+root_interval(1+b*b))
def d(J):return J0*(H(J)-1)
def Fstar(J):
    J=I(J)
    # sign of J D' - D after division by positive J0 H.
    b=ra/(2*Vt)+1/root_interval(J**2+(2*ja)**2)+1/root_interval(J**2+(2*jc)**2)
    return J*b-1+1/H(J)
def irradiance(J,be):return Vph*(I(J)+d(J))/be
def eta(J,be):
    J=I(J);return f*Erev*be/Vph*J/(J+d(J))
def sign(x):
    if x.a>0:return 1
    if x.b<0:return -1
    raise ArithmeticError(f'uncertain sign {x.dec(30)}')
def bisect(fn,lo,hi,tol=F('1e-13')):
    lo,hi=F(lo),F(hi);sgn=sign(fn(lo));assert sign(fn(hi))==-sgn
    while hi-lo>tol:
        m=(lo+hi)/2
        if sign(fn(m))==sgn:lo=m
        else:hi=m
    assert sign(fn(lo))==sgn and sign(fn(hi))==-sgn
    return I(lo,hi)
star=bisect(Fstar,0,1)
# Robust 3D cell concentration envelope, exact decimal D values.
# pxy is the spatial pitch, not the charge fraction.
pxy=F('15e-9'); L=F('0.0004'); fill=PI*F(9,2)**2/F(225)
Mrel=1/fill-1
assert Mrel.a>1
Leff=I(L)+pxy*Mrel
Jt=F('.001')*1000/(f*Erev)
# R9 certified optical upper (outward decimal end), multiplied by Jgamma.
U=F('.077031897945'); Jupper=F(1000)*U/Vph
budget=F('.5'); transport=[]
for name,nu,D,rel in [('H2',2,F('4.5e-9'),I(0)),('O2',4,F('2e-9'),Mrel)]:
    # H2 counterelectrode is uniform in the reduced model; O2 is on patterned Au disks.
    ell=I(L)+pxy*rel
    cap=budget*nu*Far*D/ell
    at_target=I(Jt)*ell/(nu*Far*D)
    Lmax=I(budget*nu*Far*D/Jupper)-pxy*rel
    assert at_target.b<budget and cap.a>Jt and Lmax.a>0
    transport.append(dict(species=name,flux_pattern='uniform' if name=='H2' else 'uniform on disks; zero outside',effective_length_m=ell.dec(16),increment_target_mol_m3=at_target.dec(12),budget_current_A_m2=cap.dec(12),optical_ceiling_increment_mol_m3=(Jupper*ell/(nu*Far*D)).dec(12),path_at_optical_ceiling_um=(Lmax*10**6).dec(10),nonuniformity_increment_target_mol_m3=(Jt*pxy*rel/(nu*Far*D)).dec(12)))
# Monotone positive load, irradiance at most 1000, same reference coefficients.
# The constant operating optimum has J* below both caps, hence globally feasible in this model.
scenarios=[]
for label,be in [('R9 nominal p=.3 numerical A',beta),('R9 optical ceiling with p=1',U)]:
    J1000=bisect(lambda j:irradiance(j,be)-1000,0,2)
    istar=irradiance(star,be); est=100*eta(star,be)
    assert istar.b<1000 and star.b<F(transport[1]['budget_current_A_m2'][0])
    scenarios.append(dict(label=label,beta=float(be),J_star_A_m2=star.dec(13),irradiance_star_W_m2=istar.dec(9),efficiency_star_percent=est.dec(10),J_at_1000_A_m2=J1000.dec(12),eta_at_1000_percent=(100*eta(J1000,be)).dec(10),at_1000_passes_budget=bool(J1000.b<F(str(transport[1]['budget_current_A_m2'][0]))),H2_star_umol_h=(f*star*F(3600)/(2*Far)).dec(12),H2_at_1000_umol_h=(f*J1000*F(3600)/(2*Far)).dec(12)))
# Two roots of eta=0.001 on the two monotone sides.
Jl=bisect(lambda j:eta(j,beta)-F('.001'),F('0.000001'),star.a)
Jr=bisect(lambda j:eta(j,beta)-F('.001'),star.b,F('.4'))
band=[irradiance(Jl,beta).dec(9),irradiance(Jr,beta).dec(9)]
assert band[1][1]<1000
# Capturing an independent Poisson clock prior to baseline survival death.
# Nominal half-life is reported for a different sample, not a device input.
tau=F('6.6e-12')
LN2=I('0.69314718055994530941723212145817656807','0.69314718055994530941723212145817656808')
# Verify ln2 enclosure independently via atanh(1/3) series.
x=F(1,3); S=2*sum((x**(2*j+1)/F(2*j+1) for j in range(55)),F(0))
rem=2*x**111/(111*(1-x*x)); assert LN2.a<=S<=S+rem<=LN2.b
kin=[]
for c in (10**10,10**11,10**12,10**13):
    a=F(c)*tau; ex=1/exp_pos(a)
    lo=(1-ex)/2; hi=1-ex/2
    row=dict(kappa_s_inv=c,a=float(a),monotone_survival_lower=lo.dec(12),monotone_survival_upper=hi.dec(12))
    if a>=2:row.update(exponential_mixture_sharp_lower=0.5,exponential_mixture_sharp_upper=(I(a)/(I(a)+LN2)).dec(12))
    kin.append(row)
# Original R9 output, recovered on 2026-12-14. Only the first reference was serialized completely.
raw=ROOT/'R10/raw/PHC_R9_analytic_disk_original.zip'
digest=hashlib.sha256(raw.read_bytes()).hexdigest();assert digest=='699f23e9978b19ddbf0b2b5ed77f965a5e1e55d36cafdaebfdff5dcda3ca06d0'
with zipfile.ZipFile(raw) as z:
    assert z.testzip() is None
    rows=json.loads(z.read('analytic_results.json'))
assert len(rows)==6 and all(x['d']==6 for x in rows)
comparisons=[]
for pixel,analytic in zip(rows[::2],rows[1::2]):
    assert pixel['nG']==analytic['nG'] and analytic['analytic']
    comparisons.append(dict(nG=analytic['nG'],A_pixel=pixel['Aau'],A_analytic=analytic['Aau'],absolute_pixel_difference=abs(pixel['Aau']-analytic['Aau']),volume_flux_difference=analytic['volume_flux_difference']))
# Store exact rational endpoints alongside display decimals.
def exact(v):
    v=I(v);return [str(v.a),str(v.b)]
certificate={'J_star':exact(star),'eta_star_nominal':exact(eta(star,beta)),'irradiance_star_nominal':exact(irradiance(star,beta)),'eta_star_upper_beta':exact(eta(star,U)),'target_current_low':exact(Jl),'target_current_high':exact(Jr),'target_irradiance_low':exact(irradiance(Jl,beta)),'target_irradiance_high':exact(irradiance(Jr,beta)),'disk_fraction':exact(fill),'O2_effective_length':exact(Leff),'O2_budget_current':exact(budget*4*Far*F('2e-9')/Leff)}
# Nontrivial exact manufactured cell identities for mode n=1 at L=p/2 etc
# are proven analytically in Supplement; arithmetic below tests dimensional envelope only.
result=dict(exact_rational_endpoints=certificate,scope='Exact rational interval calculations for stated reduced optical/electrochemical/diffusion/kinetic models; no material-specific quantum kernel, no physical reactor CFD or chemical performance claim.',r9_input_reference_sha256=hashlib.sha256((ROOT/'verification/r9_exact.json').read_bytes()).hexdigest(),python=platform.python_version(),J_star_A_m2=star.dec(13),scenarios=scenarios,eta_0p1_percent_current_band_A_m2=[Jl.dec(13),Jr.dec(13)],eta_0p1_percent_irradiance_band_W_m2=band,transport=transport,kinetics=dict(half_life_ps=6.6,source_doi='10.1021/acs.nanolett.4c06154',scope='nominal half-life on Au8.5/TiO2 at 500 nm, hypothetical independent sink, not B',rows=kin,necessary_kappa_for_90_percent_mixture_s_inv=(9*LN2/tau).dec(2)),recovered_R9=dict(archive_sha256=digest,serialized_rows=len(rows),comparison=comparisons))
(ROOT/'verification/r10_exact.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2));print('PASS: R10 exact model-level inequalities; no physical release.')
