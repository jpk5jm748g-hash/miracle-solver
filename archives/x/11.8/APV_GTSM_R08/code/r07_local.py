"""R07 exact-rational regressions and recovered solver-output audit.
This is not an independent physical many-body simulation. Run from any cwd.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import prod, comb, factorial
import json, hashlib, zipfile, sys
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
def fs(x):return str(x)
def pack(x): return {'exact':str(x),'decimal':float(x)}
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
expected={'small':'40ff3857d5ce7cd635f1c9675b551ee6d418db9b04f03bac6aaf0dba7fbe99cc','large':'82249e8861682044309141a5ce05f53390126697b1fcb38fdcadefff6309e432'}
audit={}
for size,sha in expected.items():
    loc=ROOT/'verification/github_r07/r06-recovered'/size
    arc=loc/'original-artifact.zip'; assert digest(arc)==sha
    with zipfile.ZipFile(arc) as z:
        assert z.testzip() is None
        for name in ['cs-dirac-ci.json','cs-dirac-ci.log']:
            assert z.read(name)==(loc/name).read_bytes()
    audit[size]=json.loads((loc/'cs-dirac-ci.json').read_text(),parse_float=F)
s=audit['small']; big=audit['large']
assert s['determinants']==comb(12,3)==s['even']+s['odd']
assert len(big['orbital_energies_Eh'])==12 and 'amplitude_singular_values_au' not in big
amps=s['amplitude_singular_values_au']; mean=sum(amps)/2
# Normalization is a magnitude in the computed z-component convention only.
K=mean*F(10**11)*78/F('73.23')
K_dhf=F('0.7384'); K_cc=F('0.8967'); K_final=F('0.8893')
refE=F('18535.529')/F('219474.63137')
num={
 'mean_amplitude_au':pack(mean),'normalized_z_component_magnitude':pack(K),
 'relative_singular_value_split':pack((max(amps)-min(amps))/mean),
 'relative_32_64_amplitude_change':pack(max(abs(a-b) for a,b in zip(amps,s['amplitude32_singular_values_au']))/mean),
 'reference_excitation_Eh':pack(refE),'relative_excitation_error':pack(s['target_excitation_Eh']/refE-1),
 'relative_to_published_DHF_scale':pack(K/K_dhf-1),
 'relative_to_published_RCCSDT_DC_scale':pack(K/K_cc-1),
 'relative_to_published_final_scale':pack(K/K_final-1),
 'relative_6s_7s_candidate_ionic_orbital_gap_change_large_vs_small':pack(((big['orbital_energies_Eh'][4]+big['orbital_energies_Eh'][5])-(big['orbital_energies_Eh'][2]+big['orbital_energies_Eh'][3]))/((s['orbital_energies_Eh'][4]+s['orbital_energies_Eh'][5])-(s['orbital_energies_Eh'][2]+s['orbital_energies_Eh'][3]))-1),
 'small_artifact_sha256':expected['small'],'large_artifact_sha256':expected['large'],
 'comparison_scope':'numeric comparison with published scale, not a certified angular/phase convention mapping or physical error interval',
 'larger_basis_status':'DHF only; no completed CI amplitude',
}
# Goal-functional Schur certificate. Scalar blocks here permit exact rational
# tests for both signs of A,C,B and of the two retained/omitted sources.
count=0; maxratio=F(0); worst=None
for A,C,B,u,v,f,g in product([F(-3),F(2)], [F(-6),F(5)], [F(-1),F(1,2),F(1)], [F(-2),F(1)], [F(-1),F(2)], [F(-3),F(2)], [F(-2),F(1)]):
    a,c,b=1/abs(A),abs(C),abs(B); t=b/c; q=a*b*t
    assert q<1
    S=A-B*B/C; ut=u-B*v/C; ft=f-B*g/C
    exact=ut*ft/S+v*g/C
    direct=(u*(C*f-B*g)+v*(A*g-B*f))/(A*C-B*B)
    assert exact==direct
    retained=u*f/A
    bound=a/(1-q)*(q*abs(u*f)+t*(abs(u*g)+abs(v*f))+t*t*abs(v*g))+abs(v*g)/c
    err=abs(exact-retained); assert err<=bound
    ratio=err/bound if bound else F(0)
    if ratio>maxratio: maxratio=ratio;worst=[str(x) for x in [A,C,B,u,v,f,g]]
    count+=1
# Analytic Cartesian Gaussian moments; beta=4, a=5 so (beta/(a+beta))^(3/2)=8/27 exactly.
def odd_doublefac(k):return prod(range(1,2*k,2))
beta,a=F(4),F(5); tau=beta+a
moments={}
for p,q,r in product(range(7),repeat=3):
    ex=(p,q,r)
    exact=F(0) if any(x%2 for x in ex) else F(8,27)*prod(F(odd_doublefac(x//2))/(2*tau)**(x//2) for x in ex)
    # Independent recurrence for normalized 1D Gaussian moments.
    def rec(n):
        if n==0:return F(1)
        if n==1:return F(0)
        return F(n-1)/(2*tau)*rec(n-2)
    assert exact==F(8,27)*prod(rec(x) for x in ex)
    if ex in [(0,0,0),(2,0,0),(2,2,0),(4,0,0),(1,0,0)]:moments[str(ex)]=pack(exact)
# A Gaussian mixture's fixed RMS does not identify its weak overlap.
# At a=3/2, t=R^2, F=(1+t)^(-3/2). Choose t=3,8,15 so sqrt(1+t) integer.
t0,t1,t2=F(3),F(8),F(15); w=(t2-t1)/(t2-t0)
left,right,center=F(1,8),F(1,64),F(1,27)
mix=w*left+(1-w)*right; assert w*t0+(1-w)*t2==t1 and mix>center
# Since this overlap is convex, Jensen and endpoint chord certify sharp interval.
# Exact two-point extremizers have same mean and different weak response.
# All-orders propagator derivative bound at illustrative R=4.8 fm.
M=F('91187.6')/F('197.3269804'); R=F('4.8'); x=F(3)/(M*M*R*R)
range_bounds={str(n):pack(F(odd_doublefac(n+2))*x**(n+1)) for n in range(4)}
assert range_bounds['0']['exact']==str(3*x)
# Sharp multiplicative ambiguity: point estimates are NOT confidence bounds.
# Suppose these two archival coefficient central values are admissible endpoints.
klo,khi=F('0.8893'),F('0.8977'); P=F(1)
lo,hi=P/khi,P/klo
hat=2*lo*hi/(lo+hi); radius=(hi-lo)/(hi+lo)
assert hat/lo-1==1-hat/hi==radius==(khi-klo)/(khi+klo)
# Exact positive interval inversion for all eight independent corners.
ys=(F('1.5869'),F('1.5980')); bs=(F('27.03'),F('27.10')); ks=(klo,khi)
ql=ys[0]*bs[0]/ks[1]; qu=ys[1]*bs[1]/ks[0]
for y,b,k in product(ys,bs,ks):assert ql<=y*b/k<=qu
out=dict(python=sys.version,external_audit=num,schur_exact=dict(cases=count,max_error_bound_ratio=pack(maxratio),worst_case=worst),gaussian_exact=dict(cases=7**3,moments=moments),nuclear_shape_exact=dict(mean_R2=pack(t1),mixture_weight=pack(w),sharp_min=pack(center),sharp_max=pack(mix),relative_max_minus_min=pack(mix/center-1)),scalar_propagator_peak_relative_remainder_after_order_n=range_bounds,calibration_exact=dict(historical_model_hull_not_confidence=True,relative_minimax_radius=pack(radius),optimal_inverse_estimate_for_unit_product=pack(hat),synthetic_corner_cases=8,synthetic_ratio_interval=[pack(ql),pack(qu)]))
(DATA/'r07_local.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
