#!/usr/bin/env python3
"""Exact rational post-check of executed R25 certificates (no eigenvalue solver)."""
from fractions import Fraction as F
from pathlib import Path
import json, math
R=Path(__file__).resolve().parents[1]/'results'
Z=json.loads((R/'R25_zero_sector.json').read_text())
W=json.loads((R/'R25_quartet_local.json').read_text())
assert Z['status']=='PASS' and W['status']=='PASS'
s=Z['scale']; assert Z['max_integer_row_squared_norm']+Z['max_target_abs']*s*s<2**53
assert F(Z['residual_bound'])==F(Z['residual_row_sum_numerator'],s*s)
assert F(Z['residual_bound'])<F(1,5)*Z['gram_min']
rows=[dict(sector=[0,0],dimension=Z['zero_sector_dimension'],multiplicity=1,rank_one_update=False,root_error='0',residual=Z['residual_bound'],margin_at_minus_9_6=str(F(1,5)*Z['gram_min']-F(Z['residual_bound'])))]
for ss,mult in [('01',2),('02',2),('10',2),('11',4),('12',4)]:
    data=json.loads((R/f'R25_sector_{ss}.json').read_text());assert data['status'] in ('PASS','PASS_SO_FAR') and len(data['completed'])==1
    v=data['completed'][0];assert v['sector']==list(map(int,ss));s=v['root_scale']
    assert v['max_row_norm_squared']+v['max_C_component']+v['max_rank_one_component_bound']<2**53
    assert 15*4*(data['h2_row_bound']+19)*s*s<2**53
    assert F(v['residual_bound'])==F(v['residual_numerator'],s*s)
    assert F(v['root_error_bound'])==F(5000,s)
    margin=F(v['gram_min'],5)-F(v['root_error_bound'])-F(v['residual_bound']);assert margin>0
    assert v['rank_one_update']==(ss=='11')
    rows.append(dict(sector=v['sector'],dimension=v['dimension'],multiplicity=mult,rank_one_update=v['rank_one_update'],root_error=v['root_error_bound'],residual=v['residual_bound'],margin_at_minus_9_6=str(margin)))
assert sum(x['dimension']*x['multiplicity'] for x in rows)==math.comb(30,5)==142506
assert sum(x['multiplicity']*x['rank_one_update'] for x in rows)==4
E=F(W['energy_center']);radius=F(W['radius']);assert F(W['relative_residual_squared'])<radius**2
assert W['row_bound']*W['witness_max']<2**62
assert E+radius<F(-49,5)<F(-48,5)
assert 2*radius**2<F(W['normalized_projection_error_upper'])**2*(F(W['spectral_cut'])-E)**2
b=W['best_local_certificate'];assert b['orbital']==0 and b['partner']=='both'
lb=max(abs(F(x)) for x in b['matrix_element'])-sum(abs(F(x)) for x in b['overlap'])-4*F(W['normalized_projection_error_upper'])
assert lb==F(b['lower_bound']) and lb>F(1386,10000)
gap=F(-48,5)-(E+radius);assert gap==F(342360431,10**9) and gap>F(1,3)
assert gap-2*F(4,25)>0
# R24 patch scaling: test exact finite inequalities for representative rational
# parameters; the analytic proof (not enumeration) handles all k,sigma,epsilon.
checks=0
for sigma in [F(1,1000),F(1,10),F(1),F(10)]:
    C=12*(16+4*sigma);J=math.ceil(C);a=2*J+5;s0=9*a+6;b0=16*a+12;r0=C+4*s0+32*b0+3
    for k in [1,2,5,30,100]:
        for eps in [F(1),F(1,2),F(1,100),F(1,10000)]:
            n=a*k;S=9*n+6;B=2*S-2*n;bar=C+4*S+32*B/eps+1
            assert S<=s0*k and B<=b0*k and bar+2<=r0*k/eps
            assert k*(eps/(4*k))+eps/2<eps
            checks+=1
# An optional low-temperature preparation bound from the exact finite quartet.
# exp(20) exceeds the first 61 terms of its positive series.
exp20lo=sum((F(20)**j/math.factorial(j) for j in range(61)),F(0))
assert F(142506-4,2)/exp20lo<F(1,5000)
res={'status':'PASS','dimension':142506,'representative_blocks':rows,'upper_count_below_or_at_minus_9_6':4,'exact_ground_multiplicity':4,'energy_center':str(E),'radius':str(radius),'strict_gap4_lower':str(gap),'strict_local_noncode_lower':str(lb),'symmetry_preserving_perturbation_norm':str(F(4,25)),'strict_perturbed_gap4_lower':str(gap-2*F(4,25)),'thermal_trace_distance_beta60_upper':'1/5000','patch_rational_test_cases':checks,'scope':'finite 3x5 zero-phase theorem; rare-patch scaling is proved analytically; not clean thermodynamic FCI proof'}
(R/'R25_exact.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
