import zipfile, glob, io, hashlib, json, re, os, numpy as np, fitz, collections
from pathlib import Path
P=Path('A56_inputs'); out=Path('A56/audit')
terms=re.compile(r'(?i)(?:H[_ ]?dev|H_\{?\\rm\s*dev|H_?P\b|H_?D\b|Q_?empty|no.payload|vacuum.anchor|vacuum.energy|g[_ ]?mu,s|g_\{?\\mu|transition.current|spin.{0,35}interface|micro.{0,35}(?:coupling|matrix.element)|C168)')
paths=[]; arrays=[]; hits=[]; stats={}; seen=set()
def sha(b):return hashlib.sha256(b).hexdigest()
def screen(b,n,root,depth=0):
 h=sha(b); ext=n.rsplit('.',1)[-1].lower(); stats[root][ext]+=1
 paths.append([root,n,len(b),h])
 if h in seen: return
 seen.add(h)
 if ext in ('zip','npz'):
  try:
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    if ext=='npz':
     ks=[]
     for x in z.namelist():
      try:
       a=np.load(io.BytesIO(z.read(x)),allow_pickle=False); ks.append([x,list(a.shape),str(a.dtype)])
      except Exception as e: ks.append([x,'unreadable',str(e)])
     arrays.append([root,n,h,ks])
    else:
     if depth>=12: raise RuntimeError('ZIP nesting limit')
     for f in z.infolist():
      if not f.is_dir(): screen(z.read(f),n+'!/'+f.filename,root,depth+1)
  except Exception as e: hits.append([root,n,'archive_error',str(e)])
 elif ext=='npy':
  try:
   a=np.load(io.BytesIO(b),allow_pickle=False); arrays.append([root,n,h,[[os.path.basename(n),list(a.shape),str(a.dtype)]]])
  except Exception as e: arrays.append([root,n,h,[['unreadable',str(e)]]])
 elif ext=='pdf':
  try:
   with fitz.open(stream=b,filetype='pdf') as d:
    for i,p in enumerate(d):
     t=p.get_text(); matches=list(terms.finditer(t))
     if matches: hits.append([root,n,'page '+str(i+1),[(m.group(), ' '.join(t[max(0,m.start()-80):m.end()+100].split())) for m in matches[:6]]])
  except Exception as e: hits.append([root,n,'pdf_error',str(e)])
 elif ext in ('tex','txt','json','csv','tsv','md','py','yml','yaml','m','log','r','ipynb'):
  try: t=b.decode('utf-8')
  except UnicodeDecodeError: return
  matches=list(terms.finditer(t))
  if matches: hits.append([root,n,'text',[(m.group(),' '.join(t[max(0,m.start()-80):m.end()+100].split())) for m in matches[:10]]])
for file in sorted(P.iterdir()):
 if not file.is_file(): continue
 stats[file.name]=collections.Counter()
 screen(file.read_bytes(),file.name,file.name)
 print(file.name, sum(stats[file.name].values()),flush=True)
(out/'source_members.json').write_text(json.dumps(paths,ensure_ascii=False))
(out/'source_arrays.json').write_text(json.dumps(arrays,ensure_ascii=False,indent=2))
(out/'source_hits.json').write_text(json.dumps(hits,ensure_ascii=False,indent=2))
summary={'files':len(paths),'unique_hashes':len(seen),'arrays':len(arrays),'hits':len(hits),'by_source':{k:dict(v) for k,v in stats.items()},'errors':[h for h in hits if h[2].endswith('_error')]}
(out/'source_scan_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
print(json.dumps({k:v for k,v in summary.items() if k!='by_source'},ensure_ascii=False))
