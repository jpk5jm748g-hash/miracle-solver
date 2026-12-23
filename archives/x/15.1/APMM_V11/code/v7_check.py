#!/usr/bin/env python3
"""Audit saved outputs; this does not rerun the simulations or certify continuum physics."""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
import json,hashlib
D=Path(__file__).resolve().parents[1]/'data';root=D.parent
J=lambda f:json.loads((D/f).read_text())
lo=lambda x:Decimal(x.strip('[]').split(',')[0]);hi=lambda x:Decimal(x.strip('[]').split(',')[-1])
S=J('v7_spectral.json');assert lo(S['points'][1]['lower'])>=Decimal('-1.70972') and lo(S['uniform_lower'])>=Decimal('-1.71736') and hi(S['uniform_upper'])<=Decimal('-1.17187');assert all(hi(x['criterion_upper'])<1 for x in S['points'])
P=J('v7_parent.json');assert len(P)==4 and P[-1]['dimension']==1600 and P[-1]['target_probability']>.99949 and all(x['norm_error']<1e-9 for x in P)
H=J('v7_h3_interval.json');assert H['n']==24 and hi(H['rayleigh_interval'])<=Decimal('-1.198659840665');assert lo(H['norm_without_pi6'])>0
A=J('v7_resources.json');assert A['trap']['certified_periods']==56742;assert all(Fraction(x['exact_failure'])<=Fraction(1,10**6) for x in A['sequential']);assert all(0<x['efficiency']<x['old_activity_bound_efficiency']<1 and abs(x['time_check']-x['GammaT'])<1e-6 for x in A['rate_cap']['frontier'])
G=J('v7_github_response.json');assert G['conclusion']=='success' and len(G['log_records'])==12 and G['run_id']==46585231203
# The previous version's authority is superseded; every inherited code/data/figure/requirements file is unchanged.
count=0
for line in (D/'v6_inherited_SHA256SUMS').read_text().splitlines():
    digest,name=line.split(maxsplit=1);name=name.removeprefix('*').removeprefix('./')
    if name in ('APMM_V6.pdf','APMM_V6.tex','README.md','STATUS.md'):continue
    f=root/name;assert f.is_file(),name;assert hashlib.sha256(f.read_bytes()).hexdigest()==digest,name;count+=1
print(json.dumps(dict(saved_output_consistency='PASS',inherited_non_authority_files_verified=count,scope='Output consistency, exact stored failure fractions, and SHA-256; not an independent rerun or global proof.'),indent=2))
