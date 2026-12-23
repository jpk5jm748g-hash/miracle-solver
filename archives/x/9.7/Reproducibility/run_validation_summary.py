import subprocess, glob, os, time, json, concurrent.futures
root=os.path.dirname(__file__)
scripts=sorted(glob.glob(os.path.join(root,'verify_R*.py')))+[os.path.join(root,'certify_intervals.py')]
def check(src):
 t=time.time()
 try:
  p=subprocess.run(['python','-u',os.path.basename(src)],cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=20,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'})
  return dict(script=os.path.basename(src),status='PASS' if p.returncode==0 else 'FAIL',return_code=p.returncode,seconds=round(time.time()-t,2),last_output=p.stdout[-1100:])
 except subprocess.TimeoutExpired as e:
  return dict(script=os.path.basename(src),status='TIMEOUT',seconds=round(time.time()-t,2),last_output=str((e.stdout or b'')[-450:]))
rows=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 for f in concurrent.futures.as_completed([pool.submit(check,src) for src in scripts]):
  r=f.result(); rows.append(r);print(r['script'],r['status'],r['seconds'],'s',flush=True)
with open(os.path.join(root,'regressions.json'),'w') as f:json.dump(sorted(rows,key=lambda x:x['script']),f,indent=2)
print('SUMMARY',len(rows),'PASS',sum(z['status']=='PASS' for z in rows),'FAIL',sum(z['status']=='FAIL' for z in rows),'TIMEOUT',sum(z['status']=='TIMEOUT' for z in rows),flush=True)
