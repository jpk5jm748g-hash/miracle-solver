#!/usr/bin/env python3
"""Certify stored R02 coefficients independently of floating eigensolver/proposal."""
from helium_r02 import *
p=Path('helium_r02_results.json');rs=json.loads(p.read_text());old=json.loads(Path('hylleraas_results.json').read_text())[-1]
for r in rs:
    M=None if r['mass']=='infinite' else F(r['mass'])
    f,fp,den,e,v,L=trial_cert([tuple(x) for x in r['exponents']],r['coefficients'],M)
    _,_,_,e0,v0,L0=trial_cert([tuple(x) for x in old['exponents_s_u_t']],old['coefficients_integer_common_scale_irrelevant'],M)
    assert e==F(r['trial_rayleigh']); assert ceil12(v)==F(r['variance_upper']); assert [floor12(max(L,L0)),ceil12(min(e,e0))]==list(map(F,r['best_interval']))
    AS,cEE=araki(fp,den); cN=contacts(f,den)
    if M is None:r['graph_bounds']=graph_bounds(e,v,L,cN,cEE,AS)
    r['AS_trial_exact_outward']=[str(floor12(AS[0])),str(ceil12(AS[1]))]
    print('PASS',r['mass'],r['best_interval_decimal'],r['AS_trial_exact_outward'],flush=True)
p.write_text(json.dumps(rs,indent=2)+'\n')
