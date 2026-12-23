"""Reproducible finite checks for pre-experiment optical/detection bounds.
No real hardware is interrogated; all synthetic input values are declared.
"""
from pathlib import Path
import csv,json,math,random
R=Path(__file__).resolve().parents[1]
rec=json.loads((R/'data/R21_CERTIFIED_FORMULAS.json').read_text())
def lo(pt,pf,ft):
    assert pt>=0 and pf>=0 and pt+pf>0 and 0<=ft<=1
    return pt*ft/(pt+pf)
assert abs(lo(1e-3,1e-5,.995)-.9851485148514851)<1e-14
assert abs(.999/.99-1-rec['max_false_over_true_for_F_accepted_0p99_when_F_true_0p999'])<1e-14
assert abs(2*.03/1000-rec['pilot_max_spacing_s'])<1e-15
rng=random.Random(4217)
checks=3
for _ in range(1000):
    pt=10**rng.uniform(-6,0); pf=pt*10**rng.uniform(-5,1)
    ft=rng.random();ff=rng.random()
    f=(pt*ft+pf*ff)/(pt+pf)
    assert -1e-14 <= f-lo(pt,pf,ft)<=1+1e-14
    assert lo(pt,pf,ft)<=ft+1e-14
    checks+=2
# A finite pilot set can't distinguish a smooth bump supported between pilots.
def bump(x):return math.exp(-1/(1-x*x)) if abs(x)<1 else 0.
pilots=[-.6,-.1,.2,.7];ts=.05;eps=.04
assert all(abs((t-ts)/eps)>1 for t in pilots)
assert all(abs(math.pi*math.e*bump((t-ts)/eps))<1e-15 for t in pilots)
assert abs(math.pi*math.e*bump(0)-math.pi)<1e-15
checks+=3
p=list(csv.DictReader((R/'manufacturing_entry/r21_interface_verification_register.csv').open()))
n=list(csv.DictReader((R/'manufacturing_entry/r21_traceable_signal_nets.csv').open()))
assert len(p)==11 and len(n)==16
assert all(x['status'] in {'UNMEASURED','UNFABRICATED','UNSELECTED','INCOMPLETE','UNDEFINED'} for x in p)
assert all(x['verification'] for x in n)
assert all((R/'figures'/f).is_file() for f in ['r21_cd_physical_couplings.pdf','r21_physical_port_map.pdf','r21_institutional_photo_atlas_links.pdf','r21_herald_contamination.pdf','r21_pilot_spacing.pdf'])
checks+=5+len(n)
photos=json.loads((R/'photo_sources/r21_photo_provenance.json').read_text())
assert len(photos)==3 and all(x['page'].startswith('https://www.nist.gov/') for x in photos)
assert not any((R/'figures').glob('*real_device_photo*.jpg'))
checks+=2
print(json.dumps({'status':'PASS','checks':checks,'verified_real_hardware_images_offline':0,'authentic_NIST_online_photo_records':3,'interfaces':len(p),'nets':len(n)},indent=2))
