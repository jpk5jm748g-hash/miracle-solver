"""Rigorous comparison of *different printed models* at a common temperature."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
from r008_pairing_tail import certificate
ROOT=Path(__file__).resolve().parent
T=F('2.175')
ref=json.loads((ROOT/'r006_material_audit.json').read_text())['Al'][0]
old=next(x for x in json.loads((ROOT/'r008_pairing_tail.json').read_text()) if x['alat_bohr']==7.5 and F(x['T_K'])==T)
a=next(a for a in json.loads((ROOT/'r006_al_integrals.json').read_text()) if a['artifact']==15682683832)
r=next(r for r in a['rows'] if r['width_Ry']==.02)
ref_r=next(r for r in ref['rows'] if r['width_Ry']==.02)
c=certificate(ref_r['modes'],T,F(0),False,True,256,old);assert c['negative_quadratic_upper']==old['negative_quadratic_upper']
p=ROOT/'r009_resolution_conflict.json'
saved=json.loads(p.read_text())['k16_certificate'] if '--verify' in sys.argv else None
cert=certificate(r['modes'],T,F('.01'),False,False,256,saved)
out=dict(T_K=str(T),q_mesh=4,width_Ry=.02,k16_artifact=a['artifact'],k24_artifact=ref['artifact'],k16_mass_exact=r['lambda_exact_printed'],k24_mass_exact=ref_r['lambda_exact_printed'],k16_certificate=cert,k24_negative_quadratic_upper=c['negative_quadratic_upper'],scope='Opposite exact threshold signs for two literal discrete spectra, no inference of physical Tc.')
if saved is not None:assert out==json.loads(p.read_text())
else:p.write_text(json.dumps(out,separators=(',',':'))+'\n')
print({k:v for k,v in out.items() if k!='k16_certificate'});print({k:v for k,v in cert.items() if k!='factor'})
