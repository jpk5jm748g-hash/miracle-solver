#!/usr/bin/env python3
"""Execute existing active validation scripts with bounded per-test wall time."""
from pathlib import Path
import json, subprocess, sys, time
ROOT=Path(__file__).resolve().parent.parent
names=['r02_property_tests.py','r07_property_tests.py','r08_property_tests.py','r09_validation.py','r10_regression_fast.py']+[
 f'r{x:02d}_validate.py' for x in range(11,27) if (ROOT/'src'/f'r{x:02d}_validate.py').exists()]+['r29_validate.py','r32_transition_bounds.py','r33_exact_flux_validate.py']
part=(sys.argv[1] if len(sys.argv)>1 else 'all')
if part=='core': names=names[:5]
elif part=='mid': names=names[5:15]
elif part=='late': names=names[15:]
results=[]
for name in names:
 start=time.monotonic()
 try:
  proc=subprocess.run([sys.executable,str(ROOT/'src'/name)],cwd=ROOT,capture_output=True,text=True,timeout=45)
  err=(proc.stderr or '')[-1300:];s=(proc.stdout or '')[-1200:]; code=proc.returncode
 except subprocess.TimeoutExpired as e:
  err=f'timeout 45 s: {str(e)[:250]}';s='';code=124
 result=dict(name=name,code=code,seconds=round(time.monotonic()-start,2),stdout_tail=s,stderr_tail=err)
 results.append(result)
 print(('PASS' if code==0 else 'FAIL'),name,f'{result["seconds"]:.2f}s',flush=True)
 if code!=0: print('  last output', (err or s)[-300:],flush=True)
(ROOT/f'audit/REGRESSION_R33_{part}.json').write_text(json.dumps(results,indent=2))
print('COUNTS',len(results),sum(r['code']==0 for r in results),'PASS',sum(r['code']!=0 for r in results),'FAIL')
