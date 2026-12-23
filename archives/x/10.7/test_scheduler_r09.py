#!/usr/bin/env python3
"""Compile, cross-check old schedule, run the selected R09 full-block scheduler."""
import subprocess,tempfile,json,hashlib,time,platform
from fractions import Fraction as F
from pathlib import Path
from test_r09 import fixture,digest
P=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix='qrng9sched-') as d:
    t=Path(d); old=t/'old';new=t/'new';s=t/'seed'
    for src,out in [('scheduler_r07.cpp',old),('scheduler_r09.cpp',new)]:
        subprocess.run(['g++','-O3','-std=c++17',str(P/src),'-o',str(out)],check=True)
    s.write_bytes(fixture(50_000,'R09-compatibility'))
    subprocess.run([str(old),'100000','50000',str(s),str(t/'a')],check=True)
    subprocess.run([str(new),'100000','50000','93','2000',str(s),str(t/'b')],check=True)
    assert (t/'a').read_bytes()==(t/'b').read_bytes()
    z=json.loads((P/'design_r09.json').read_text())['best_grid'];n=z['n'];L=z['settings_seed_bits'];g=F(z['gamma'])
    s.write_bytes(fixture(L,'R09-full-schedule-fixture'))
    start=time.monotonic();o=t/'schedule'
    rep=json.loads(subprocess.check_output([str(new),str(n),str(L),str(g.numerator),str(g.denominator),str(s),str(o)],text=True));assert o.stat().st_size==n
    counts=[0]*5
    with o.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            for i in range(5):counts[i]+=chunk.count(i)
    assert counts==rep['counts'] and sum(counts)==n and sum(counts[1:])<=z['test_cap']
    rep.update(compatibility_symbols=100000,compatibility_full_equality=True,independent_count_check=True,settings_seed_bits=L,seed_sha256=digest(s),schedule_sha256=digest(o),wall_seconds=time.monotonic()-start,scope='One full deterministic settings block; not proof of seed independence, not the same fixture as separate extraction test, not acquired Bell data.')
    (P/'verification_scheduler_r09.json').write_text(json.dumps(rep,indent=2)+'\n');print(json.dumps(rep),flush=True)
