"""Exact finite-candidate robustness to independent resolution choices.
These are comparisons of saved printed models, not statistical confidence intervals.
"""
from pathlib import Path
from fractions import Fraction as F
from r008_na_audit import load,read_xml,RELAX,GPa
import json,itertools
ROOT=Path(__file__).resolve().parent
rows=[]
for phase,aid,dig in RELAX:
    with load(aid,dig) as z:
        n,v,e,gap,cell=read_xml(z,'final.xml');rows.append(dict(phase=phase,level='80-relaxed',aid=aid,V=str(v),E=str(e)))
for phase,aid,dig in json.loads((ROOT/'r008_resolution_artifacts.json').read_text()):
    with load(aid,dig) as z:
        for r in json.loads(z.read('results.json')):
            k=r['k'];n,v,e,gap,cell=read_xml(z,f'na_100_{k}.xml');rows.append(dict(phase=phase,level=f'100-k{k}',aid=aid,V=str(v),E=str(e)))
A=[r for r in rows if r['phase']=='hP4']; B=[r for r in rows if r['phase']!='hP4']; assert len(A)==3 and len(B)==9
comparisons=[]
for a,b in itertools.product(A,B):
    dv=F(b['V'])-F(a['V']);de=F(b['E'])-F(a['E']);assert dv>0
    p=-GPa*de/dv
    comparisons.append(dict(hP4_level=a['level'],other=b['phase'],other_level=b['level'],cross_GPa=str(p),cross_display=float(p),margin200_meV=float(1000*(de+200*dv/GPa)),dv=str(dv),de=str(de)))
threshold=max(F(r['cross_GPa']) for r in comparisons)
results=[]
for P in [150,175,185,190,195,200,210,225,250,300]:
    d=min(F(r['de'])+P*F(r['dv'])/GPa for r in comparisons)
    results.append(dict(P_GPa=P,worst_pair_gap_meV=float(d*1000),half_margin_meV=float(d*500) if d>0 else None,exact_gap=str(d)))
out=dict(scope='All 27 independent choices among 3 printed hP4 and 9 printed competing cells; frozen affine models only; no enclosure of true equilibrium or nuclear Gibbs energy.',rows=rows,comparisons=comparisons,threshold_GPa_exact=str(threshold),threshold_display=float(threshold),pressure_scan=results)
(ROOT/'r009_na_robust.json').write_text(json.dumps(out,indent=2)+'\n');print('threshold',float(threshold));print(results)
