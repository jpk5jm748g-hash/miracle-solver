"""Inventory all R10 theorem declarations; execute bounded-time regressions.
Inventory and code regression are not independent formal proof checking.
Run python code/audit_r11.py [1|2] to reproduce the recorded two batches.
"""
import re,sys,json,os,subprocess,concurrent.futures,csv
from pathlib import Path
root=Path(__file__).resolve().parents[1];result=root/'results';(result/'r11_regression').mkdir(exist_ok=True)
pat=re.compile(r'\\begin\{(theorem|lemma|proposition|corollary)\}(?:\[([^\n]*?)\])?')
rows=[]
for p in sorted((root/'source').glob('*.tex')):
 if 'R11' in p.name or p.name=='r11_numerics.tex':continue
 for i,l in enumerate(p.read_text().splitlines(),1):
  m=pat.search(l)
  if m:
   rows.append([p.name,i,m[1],m[2] or '(untitled)', 'R10 historical statement inventoried; see audit notes for proof interfaces'])
assert len(rows)==74,len(rows)
with (result/'R10_theorem_inventory.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['source','line','kind','title','scope']);w.writerows(rows)
sets=[['independent_verify.py','all_slice_canonical_sampler.py','two_slice_convexity.py','weak_hopping_clusters.py','finite_density_ring_array.py','dobrushin_influence_verify.py','trotter_effective_verify.py','commuting_charge_3d_verify.py','verify_hole_down_3d.py','repulsive_duhamel_verification.py','torus_3d_repulsive_verify.py','kramers_soc_verify.py'],['broken_symmetry_two_slice.py','soc_gauge_holonomy_verify.py','canonical_sector_extension.py','verify_sector_gram.py','verify_3d_gram_geometry.py','verify_doped_two_slice_20261121.py','verify_static_down_20261121.py','verify_falicov_dobrushin_20261122.py','verify_telescoping_fpras_20261122.py','verify_refined_dobrushin_20261124.py','verify_high_hopping_20261124.py','verify_euler_cluster_r10.py','verify_pinned_sampling_r10.py','euler_fptas_r10.py']]
idx=int(sys.argv[1])-1 if len(sys.argv)>1 else 0
# Reproduce default independent checks. Timeout is a resource limit, not a proof failure.
def run(name):
 args=[sys.executable,'code/'+name]
 if name=='finite_density_ring_array.py':args+=['--outdir','results']
 if name=='verify_hole_down_3d.py':args+=['--output','results/hole_down_3d_verification.json']
 env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
 try:
  p=subprocess.run(args,cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=10)
  status='PASS' if p.returncode==0 else f'EXIT_{p.returncode}';log=p.stdout
 except subprocess.TimeoutExpired as e:status='TIMEOUT';log=e.stdout or b''
 (result/'r11_regression'/f'{name}.txt').write_bytes(log)
 return {'script':name,'status':status}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:out=list(pool.map(run,sets[idx]))
(result/f'r11_regression_batch{idx+1}.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
