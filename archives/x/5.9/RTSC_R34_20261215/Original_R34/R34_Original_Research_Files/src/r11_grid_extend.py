import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r10_infinite_frequency import calc
r=Path(__file__).resolve().parent.parent/'results'
for n in [64]:
 for s,mu in [('full',0),('even',.12),('odd-even',0)]:
  print('START',n,s,mu,flush=True)
  x=calc(n,6,nt=128,include_bound=False,sector=s,mu_star=mu)
  with open(r/'r11_grid_scan.jsonl','a') as f:f.write(json.dumps(x)+'\n')
  print('DONE',x['eigenvalue'],flush=True)
