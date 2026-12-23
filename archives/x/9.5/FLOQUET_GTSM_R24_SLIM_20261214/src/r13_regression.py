#!/usr/bin/env python3
"""All R1--R13 reproducibility checks. Timeouts are errors, never silently PASS."""
import os,sys,subprocess,json,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
scripts=['verify.py','verify_r2.py','verify_r3.py','verify_r4.py','verify_r5.py',
         'verify_r6.py','verify_r8_faithful.py','verify_r9.py','verify_r10.py','verify_r11.py',
         'audit_r3_constants.py','audit_r4_moments.py','audit_r5_parity.py','audit_r6_exact.py',
         'audit_r7_unital.py','audit_r10_exact.py','audit_r12_exact.py','verify_r12.py','verify_r13.py']
logs=root/'audit_logs';logs.mkdir(exist_ok=True)
results=[]
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
for file in scripts:
    t0=time.perf_counter()
    try:
        r=subprocess.run([sys.executable,str(root/'src'/file)],cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                         env=env,text=True,timeout=105)
        message=r.stdout
        code=r.returncode
    except subprocess.TimeoutExpired as e:
        code=124;message=f'TIMEOUT: {file}\n{e}'
    (logs/f'current_{file.replace(".py",".log")}').write_text(message)
    info={'script':file,'exit_code':code,'elapsed_s':round(time.perf_counter()-t0,2)}
    results.append(info)
    print(file,'PASS' if code==0 else 'FAIL',info['elapsed_s'],flush=True)
    if code: print(message[-1200:],flush=True)
status={'count':len(scripts),'passed':sum(x['exit_code']==0 for x in results),'details':results}
(logs/'R13_regression_summary.json').write_text(json.dumps(status,indent=2)+'\n')
if status['passed']!=len(scripts): sys.exit(1)
print('R13 REGRESSION PASS',len(scripts),'/',len(scripts),flush=True)
