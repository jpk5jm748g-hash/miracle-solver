"""Portable ngspice/iverilog reproduction of R04 models on an authorized host.
The exact executed Deepnote cells are saved in the linked project; these local
inputs may use different PWL sampling. This script is not a substitute for the
recorded external snapshots. No installation or network access is automatic.
"""
import argparse,subprocess,sys,shutil,re,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1];a=2.0678338484619295e-15/(2*np.pi)
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);args=p.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
records={}
def run(argv):
 if shutil.which(str(argv[0])) is None:return {'status':'MISSING_EXECUTABLE'}
 try:
  r=subprocess.run([str(z) for z in argv],cwd=out,capture_output=True,text=True,timeout=360)
  return {'exit_code':r.returncode,'log':r.stdout+r.stderr}
 except Exception as e:return {'error':repr(e)}
for name,nodes in [('jtl_rcsj',['v(a)','v(b)','v(c)']),('jtl_optimized',['v(a)','v(b)','v(c)']),('shaped_jj',['v(a)']),('staggered_3jj',['v(n1)','v(n2)','v(n3)']),('slew_jj',['v(n1)']),('series3_r04',['v(a,b)','v(b,c)','v(c)']),('series3_opt_r04',['v(a,b)','v(b,c)','v(c)']),('memory2_r04',['v(phase)','v(a)'])]:
 deck=(root/'code'/f'{name}.cir').read_text();deck=re.sub(r'(?im)^wrdata\s+.*$',f'wrdata {name}.dat '+' '.join(nodes),deck)
 if 'set wr_singlescale' not in deck:deck=deck.replace('.control\n','.control\nset wr_singlescale\n')
 if 'set numdgt=17' not in deck:deck=deck.replace('.control\n','.control\nset numdgt=17\n')
 (out/(name+'.cir')).write_text(deck);rec=run(['ngspice','-b',name+'.cir']);records[name]=rec
 if rec.get('exit_code')!=0:continue
 try:
  z=np.loadtxt(out/(name+'.dat'),ndmin=2);assert z.shape[1]==len(nodes)+1 and np.isfinite(z).all() and np.all(np.diff(z[:,0])>0)
  if name=='memory2_r04':
   from scipy.optimize import brentq
   x=brentq(lambda y:y-2*np.sin(y),1,3);tau=a/(.002*.025);first=np.interp((240.5-1e-4)*tau,z[:,0],z[:,1]);last=z[-1,1];rec['phase_error']=float(max(abs(first-(np.pi+x)),abs(last-(np.pi-x))));rec['check']=bool(rec['phase_error']<.01)
  else:
   vals=np.trapezoid(z[:,1:],z[:,0],axis=0)/(2*np.pi*a);rec['ratios']=vals.tolist();rec['check']=bool(max(abs(vals-1))<.02)
 except Exception as e:rec['check']=False;rec['error']=repr(e)
for name,source,tb,expected in [('hdl8','sfq_add.v','tb_sfq_add.v','PASS: 65536'),('hdl32','sfq_prefix32.v','tb_sfq_prefix32.v','PASS: 10040')]:
 compile=run(['iverilog','-g2012','-o',name+'.vvp',root/'code'/source,root/'code'/tb]);execute=run(['vvp',name+'.vvp']) if compile.get('exit_code')==0 else {};records[name]={'compile':compile,'execute':execute,'check':execute.get('exit_code')==0 and expected in execute.get('log','')}
(out/'r04_portable_external_results.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))
