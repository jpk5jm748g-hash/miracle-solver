"""Offline deterministic verification of the final ion--photon research artifact.
Verifies the declared finite mathematical bounds, provenance, and source presence.
This cannot test unbuilt physical hardware.
"""
from pathlib import Path
from fractions import Fraction
from math import comb
import json,math
ROOT=Path(__file__).resolve().parents[1]
rec=json.loads((ROOT/'data/R19_RESULTS.json').read_text())
coeff=list(map(Fraction,rec['exact_analyzer']['polynomial_coefficients']))
r=1e-4
p20=sum(float(x)*r**i for i,x in enumerate(coeff))
lower=(1-r)**250*p20
upper=comb(270,2)*r*r
assert abs(p20-1.2004452404601447e-6)<1e-17
assert abs(lower-1.1708046782636806e-6)<1e-17
assert abs(upper-0.00036315)<1e-16
assert 0<lower<p20<upper
# Exact conditional ledger for a deliberately correlated 3-step path distribution.
paths={('1','1','1'):.08,('1','1','0'):.17,('1','0','0'):.15,('0','0','0'):.60}
p1=sum(v for b,v in paths.items() if b[0]=='1')
p12=sum(v for b,v in paths.items() if b[0:2]==('1','1'))
p123=paths['1','1','1']
assert abs(p1*(p12/p1)*(p123/p12)-p123)<1e-15
fibermodel=10**(-.2*14.4/10)
deployed=10**(-10.4/10)
assert fibermodel>deployed
images=json.loads((ROOT/'photo_sources/photo_provenance.json').read_text())
assert len(images['authentic_real_images'])==3 and images['remote_images_embedded_offline'] is False
assert all('nist.gov' in p['source'] for p in images['authentic_real_images'])
assert all((ROOT/'figures'/x).exists() for x in ('physical_system_wiring.pdf','three_ring_active_bypass.pdf','dual_fault_exact_bracket.pdf','deployed_link_attenuation.pdf'))
assert not any(ROOT.rglob('*photorealistic_concept*'))
print(json.dumps({'result':'PASS','two_site_pairs_exact':190,'full_site_pairs':36315,'not_quantum_enumerated_pairs':36125,'at_r':r,'exact_analyzer_probability':p20,'full_lower':lower,'full_pair_union_upper':upper,'published_deployed_fiber_transmission':deployed,'reference_bare_fiber_transmission':fibermodel,'authentic_photo_sources_external_only':3,'actual_integrated_device_photograph_present':False},indent=2))
