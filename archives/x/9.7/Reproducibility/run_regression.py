#!/usr/bin/env python3
"""Replay every R53 recorded numeric check and the additional R53 instrument test."""
import json, subprocess, sys, time
from pathlib import Path
root=Path(__file__).resolve().parent
baseline=json.loads((root/'regression.json').read_text())
assert len(baseline)==26
list_names=[a['script'] for a in baseline]+['verify_instrument.py']
assert len(set(list_names))==27
logs=root/'R54_LOGS';logs.mkdir(exist_ok=True)
records=[]
for j,name in enumerate(list_names,1):
    start=time.monotonic()
    try:
        p=subprocess.run([sys.executable,'-B',str(root/name)],cwd=root,capture_output=True,text=True,timeout=100,check=False)
        status='PASS' if p.returncode==0 else 'FAIL'
        output=p.stdout+'\n'+p.stderr
        ret=p.returncode
    except Exception as e:
        status='ERROR';output=repr(e);ret=-1
    el=time.monotonic()-start
    (logs/f'{j:02d}_{name.replace(".py","")}.log').write_text(output)
    rec={'script':name,'status':status,'returncode':ret,'elapsed_seconds':round(el,3)}
    records.append(rec)
    print(f'{j:02d}/27 {status} {name} {el:.2f}s',flush=True)
    (root/'regression_02.json').write_text(json.dumps(records,indent=2)+'\n')
print(f'PASS {sum(x["status"]=="PASS" for x in records)}/27',flush=True)
if not all(x['status']=='PASS' for x in records):raise SystemExit(1)
