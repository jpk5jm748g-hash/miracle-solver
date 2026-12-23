#!/usr/bin/env python3
"""Revalidate the supplied fixed Hylleraas rational trial certificates without eigensolving."""
from hylleraas_cert import *
recs=json.loads(Path('hylleraas_results.json').read_text())
for r in recs:
    es=r['exponents_s_u_t']; cs=r['coefficients_integer_common_scale_irrelevant']
    f=sum(c*ss**i*uu**j*tt**k for (i,j,k),c in zip(es,cs));fp=dict_poly(f);pn=dict_poly(Hnum(f))
    den=I(pmul(pmul(fp,fp),dict_poly(w)));e=I(pmul(fp,pn))/den;assert e==F(r['exact_rayleigh'])
    q=scale(norm_h2(pn),1/den);v=q[1]-e**2;assert 0<=v<=F(r['variance_upper_Ha2'])
    lo=e-v/(F(-5,2)-e);assert F(r['ground_lower_Ha'])<=lo<=e<=F(r['ground_upper_Ha'])
    print(f"degree {r['degree']}: PASS frozen polynomial Rayleigh/residual/Temple")
from gaussian_helium import certify
for r in json.loads(Path('gaussian_results.json').read_text()):
    l,u=certify([tuple(map(F,p)) for p in r['basis']],r['coefficients_integer_common_scale_irrelevant'])
    assert (l,u)==tuple(map(F,r['trial_energy_interval_Ha']))
    print(f"ECG {r['N']}: PASS frozen trial Rayleigh interval")
