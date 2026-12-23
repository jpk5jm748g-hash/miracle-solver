#!/usr/bin/env python3
"""Reuse the frozen 56-vector response coefficients with independently tightened
scalar energy, source, contact, and moment bounds. No new floating solves."""
import json
from pathlib import Path
from fractions import Fraction as F
from observables_r03 import ru,rl
import hylleraas_cert as h
import response_r06 as v

def run():
    data=json.loads(Path('response_r06_matrix.json').read_text());prev=json.loads(Path('response_r06_results.json').read_text());obs=json.loads(Path('observables_r06_results.json').read_text());tail=json.loads(Path('vector_tail_r05_results.json').read_text());src=json.loads(Path(data['source']).read_text())
    beta=F(obs['beta']);e=F(src['rayleigh']);var=F(src['variance_upper']);L,U=map(F,obs['energy_interval']);assert L<=U<=e<beta
    q=min(var/(beta-e)**2,(e-L)/(beta-U));a=ru(2*q/(1+rl(1-q)));Y=2*a+ru(4*a*a+e-L)
    data['source_error']=str(h.ceil12(2*Y));data['energy_error']=str(h.ceil12(e-L));data['energy_upper']=str(U)
    print('refined source bounds',data['source_error'],data['energy_error'],flush=True)
    old={x['k']:x for x in prev['points']};pts=v.points(data,obs,list(map(F,old)),old);ans=v.integrate(pts,obs,U,tail,prev['bethe_interval']);ans.update({'source':data['source'],'basis_size':len(data['S']),'source_error':data['source_error'],'energy_error':data['energy_error'],'points':[{k:p[k] for k in ['k','G','G_R','J_lower']} for p in pts if p['k']!='0']})
    Path('response_r06_refined_results.json').write_text(json.dumps(ans,separators=(',',':'))+'\n');print({k:x for k,x in ans.items() if k!='points'},flush=True)
if __name__=='__main__':run()
