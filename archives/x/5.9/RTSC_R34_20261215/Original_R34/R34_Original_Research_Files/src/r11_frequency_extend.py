import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r10_infinite_frequency import calc
r=Path(__file__).resolve().parent.parent/'results'
for n,m in [(32,16),(48,16),(64,16)]:
 for s,mu in [('full',0),('even',.12)]:
  print('START',n,m,s,mu,flush=True)
  x=calc(n,m,nt=128,include_bound=False,sector=s,mu_star=mu)
  with open(r/'r11_grid_scan.jsonl','a') as f:f.write(json.dumps(x)+'\n')
  print('DONE',x['eigenvalue'],flush=True)
