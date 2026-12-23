import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r10_infinite_frequency import calc
start=time.time();base=Path(__file__).parent.parent
for n in [24,32,40,48]:
 for sector,mu in [('full',0),('even',.12),('odd-even',0)]:
  print('START',n,sector,mu,flush=True)
  a=calc(n,6,nt=128,include_bound=False,sector=sector,mu_star=mu)
  with open(base/'results/r11_grid_scan.jsonl','a') as f:f.write(json.dumps(a)+'\n')
  print('DONE',n,sector,mu,a['eigenvalue'],a['ritz_residual'],round(time.time()-start,2),flush=True)
