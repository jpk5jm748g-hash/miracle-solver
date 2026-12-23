"""Rerun archived programs unchanged and compare their JSON output with the stored files."""
import json,os,re,shutil,subprocess,sys,time
from fractions import Fraction
k,n,TO=map(int,sys.argv[1:4]);A=os.path.abspath('archives');W='/tmp/run'
VOL=re.compile(r'time|second|elapsed|date|sha|python|numpy|scipy|sympy|version|platform|runtime|wall|machine|environment',re.I)
def flat(o,k=''):
    if isinstance(o,dict):
        for a,b in o.items():
            if not VOL.search(str(a)):yield from flat(b,k+'/'+str(a))
    elif isinstance(o,list):
        for i,b in enumerate(o):yield from flat(b,k+'/'+str(i))
    else:yield k,o
def val(x):
    if isinstance(x,bool) or x is None:return x
    try:return Fraction(x)
    except Exception:return x
def cmp(a,b):
    A=dict(flat(json.load(open(a))));B=dict(flat(json.load(open(b))));d=[]
    for q,v in A.items():
        if q not in B:d.append((q,str(v)[:300],'missing'));continue
        x,y=val(v),val(B[q])
        if isinstance(x,Fraction) and isinstance(y,Fraction):
            if x!=y and abs(x-y)>max(abs(x),abs(y))/10**9 and abs(x-y)>Fraction(1,10**12):d.append((q,str(v)[:300],str(B[q])[:300]))
        elif x!=y and (x==x or y==y):d.append((q,str(v)[:300],str(B[q])[:300]))
    return len(A),len(d),d[:40]
jobs=json.load(open('jobs.json'))[k::n];os.makedirs('out',exist_ok=True)
with open(f'out/shard{k}.jsonl','w') as g:
    for b,s,p in jobs:
        src=f'{A}/{b}/{s}';wd=f'{W}/{b}_{s}';shutil.rmtree(wd,ignore_errors=True);shutil.copytree(src,wd)
        cw=[os.path.dirname(p)];x=cw[0]
        while x:x=os.path.dirname(x);cw.append(x)
        env=dict(os.environ,MPLBACKEND='Agg',OMP_NUM_THREADS='2',PYTHONDONTWRITEBYTECODE='1');t0=time.time();st='FAIL';err=out=''
        for c in cw:
            try:r=subprocess.run([sys.executable,os.path.join(wd,p)],cwd=os.path.join(wd,c),env=env,capture_output=True,text=True,errors='ignore',timeout=TO)
            except subprocess.TimeoutExpired:st='TIMEOUT';break
            err=r.stderr[-1500:];out=r.stdout[-1500:];st='OK' if r.returncode==0 else 'FAIL'
            if r.returncode==0 or 'FileNotFound' not in r.stderr:break
        ch=[]
        for dp,_,fs in os.walk(wd):
            for f in fs:
                q=os.path.join(dp,f);o=os.path.join(src,os.path.relpath(q,wd))
                if f.endswith('.json') and os.path.exists(o) and os.path.getmtime(q)>=t0-1:
                    try:ch.append([os.path.relpath(q,wd),*cmp(o,q)])
                    except Exception as e:ch.append([os.path.relpath(q,wd),repr(e)])
        g.write(json.dumps(dict(b=b,s=s,p=p,st=st,t=round(time.time()-t0,1),err=err,out=out,ch=ch))+'\n');g.flush();print(st,s,p,round(time.time()-t0),flush=True)
