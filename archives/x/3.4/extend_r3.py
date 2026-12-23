from verify_r3 import *
R=8;rows=list(csv.DictReader((ROOT/'local_r3.csv').open()));trials=json.loads((ROOT/'trials_r3.json').read_text())
for p in (0,1):
 B=list(basis(R,p));A,b=matrices(B);j=np.array([sum(v*J.get(s,0) for s,v in w.items()) for w in B]);
 for eta in map(F,(['0'] if p==0 else [])+['1/4','1/2','1','2','4']):
  kind='lower' if p else ('upper' if eta else 'drude')
  if eta:
   a=float(eta)*np.sqrt(2);AA=vstack([A,a*eye(len(B))],format='csr');bb=np.r_[np.zeros(A.shape[0]),j/a] if p else np.r_[b,np.zeros(len(B))]
  else:AA=A;bb=b
  y=lsmr(AA,bb,atol=1e-11,btol=1e-11,maxiter=4000)[0];X,AX,c=trial(B,y);v=evaltrial(X,AX,eta,kind)
  rows.append({'support':R,'eta':str(eta),'kind':kind,'basis':len(B),'exact':str(v),'value':float(v)});trials.append({'support':R,'eta':str(eta),'kind':kind,'coefficients':c,'scale':S,'exact':str(v)});print(R,kind,eta,float(v),flush=True)
with (ROOT/'local_r3.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(ROOT/'trials_r3.json').write_text(json.dumps(trials,separators=(',',':'))+'\n')
s=json.loads((ROOT/'verification_r3.json').read_text());s['best_local_drude']=min((r for r in rows if r['kind']=='drude'),key=lambda r:F(r['exact']));s['best_local_abel']=[]
for eta in ['1/4','1/2','1','2','4']:
 v=[r for r in rows if r['eta']==eta];l=max((r for r in v if r['kind']=='lower'),key=lambda r:F(r['exact']));u=min((r for r in v if r['kind']=='upper'),key=lambda r:F(r['exact']));assert F(l['exact'])<=F(u['exact']);s['best_local_abel'].append({'eta':eta,'lower':l,'upper':u})
(ROOT/'verification_r3.json').write_text(json.dumps(s,indent=2)+'\n')
