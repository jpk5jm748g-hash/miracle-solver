"""Higher revival integer tradeoff with actual routing and extension bounds."""
import verify_r24_cert as c
from verify_r24_cert import ROOT,json
if __name__=='__main__':
 out=[];p=ROOT/'results/r24_tradeoff.json'
 for m in [3,4,6]:
  for case in ['nominal','stress']:
   out.append(c.run(case,sub=4,m=m,xwidth=.010,zzwidth=.006));p.write_text(json.dumps(out,indent=2))
