"""External independent solver driver. Never marks an absent solver PASS.
Creates machine-readable command status, raw logs and waveform checks in output directory.
Usage: python code/run_external.py --out /path/to/results
"""
import argparse, subprocess, shutil, sys, json, hashlib, platform,re
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,required=True);a=parser.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
records=[]
def run(name,args):
 rec={'name':name,'argv':[str(x) for x in args]}; exe=shutil.which(str(args[0])); rec['executable']=exe
 if not exe:rec['status']='MISSING_EXECUTABLE';records.append(rec);return False
 try:
  r=subprocess.run([str(x) for x in args],cwd=out,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=360);(out/(name+'.log')).write_text(r.stdout);rec.update(exit_code=r.returncode,status='EXECUTED_OK' if r.returncode==0 else 'FAILED');records.append(rec);return r.returncode==0
 except subprocess.TimeoutExpired:rec['status']='TIMEOUT';records.append(rec);return False
for exe,flag in [('ngspice','--version'),('iverilog','-V'),('vvp','-V')]:run(exe+'_version',[exe,flag])
phi0=2.0678338484619295e-15
for name,n in [('jtl_rcsj',3),('jtl_optimized',3),('shaped_jj',1),('staggered_3jj',3),('slew_jj',1)]:
 # Standardize output layout to one time column + N voltages, no hidden normalization.
 deck=(ROOT/'code'/f'{name}.cir').read_text(); nodes=['a','b','c'] if name.startswith('jtl') else ['a'] if name=='shaped_jj' else ['n'+str(j+1) for j in range(n)]
 deck=re.sub(r'(?im)^wrdata\s+.*$',f'wrdata {name}_raw.dat '+' '.join('v('+x+')' for x in nodes),deck)
 if 'set wr_singlescale' not in deck: deck=deck.replace('.control\n','.control\nset wr_singlescale\n')
 p=out/f'{name}.cir';p.write_text(deck)
 if run(name,['ngspice','-b',p]):
  rec=records[-1]
  try:
   z=np.loadtxt(out/f'{name}_raw.dat',ndmin=2);assert z.shape[1]==n+1 and len(z)>3 and np.isfinite(z).all() and np.all(np.diff(z[:,0])>0)
   area=np.trapezoid(z[:,1:],z[:,0],axis=0)/phi0; rec['flux_quantum_ratios']=area.tolist(); rec['waveform_check']='PASS' if max(abs(area-1))<.02 else 'FAIL'
  except Exception as ex:rec['waveform_check']='ERROR';rec['reason']=str(ex)
for label,src,tb in [('hdl8','sfq_add.v','tb_sfq_add.v'),('hdl32','sfq_prefix32.v','tb_sfq_prefix32.v')]:
 vvp=out/(label+'.vvp');ok=run(label+'_compile',['iverilog','-g2012','-o',vvp,ROOT/'code'/src,ROOT/'code'/tb]);
 if ok:
  ok2=run(label+'_run',['vvp',vvp]); records[-1]['testbench_pass']=bool(ok2 and 'PASS:' in (out/(label+'_run.log')).read_text())
report={'scope':'Independent transient/RTL regression; not interval SDE, physical BER, PDK, or hardware validation','host':platform.platform(),'python':sys.version,'records':records,'source_manifest_sha256':hashlib.sha256((ROOT/'SHA256SUMS.txt').read_bytes()).hexdigest() if (ROOT/'SHA256SUMS.txt').exists() else None};(out/'external_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
