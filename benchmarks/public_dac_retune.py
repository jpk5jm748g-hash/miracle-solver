#!/usr/bin/env python3
"""Public loaded-CDAC endpoint voltage retuning, then held-out code tests."""
import pathlib,subprocess,re,json,hashlib,sys,concurrent.futures
from fractions import Fraction as F
import public_converter_repair as base
ROOT=pathlib.Path("audit").resolve();ROOT.mkdir(exist_ok=True)
def run(case,label,cm=.4,ref=1.3125):
 deck,metrics=base.loaded_dac(case)
 deck=deck.replace("Vcm cm 0 .4",f"Vcm cm 0 {cm:.14g}").replace("Vref rs 0 1.3125",f"Vref rs 0 {ref:.14g}")
 folder=ROOT/label;folder.mkdir(exist_ok=True);f=folder/"test.cir";f.write_text(deck)
 try:
  r=subprocess.run(["ngspice","-b",str(f)],cwd=folder,capture_output=True,text=True,timeout=120);log=r.stdout+r.stderr
  rc=r.returncode
 except subprocess.TimeoutExpired as e:
  log=((e.stdout or b"")+(e.stderr or b"")).decode(errors="replace");rc=-1
 (folder/"test.log").write_text(log)
 vals={}
 for k in metrics:
  m=re.findall(r"^\s*"+k+r"\s*=\s*([-+0-9.eE]+)",log,re.M|re.I)
  if m:vals[k]=float(m[-1])
 return dict(label=label,case=case,cm=cm,ref=ref,rc=rc,vals=vals,missing=sorted(set(metrics)-set(vals)),diagnostics=[x[:300] for x in log.splitlines() if re.search(r"\b(error|failed|aborted|timestep too small)\b",x,re.I)][:20],deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(log.encode()).hexdigest())
def main():
 i=int(sys.argv[1]);c,t,v=[("ss",0,1.62),("tt",27,1.8),("ff",85,1.95)][i]
 records=[]
 # Fit only from zero and full-scale endpoints, one independent baseline run.
 a=run((c,t,v,0,4095),"baseline_endpoints")
 records.append(a);print("BASELINE",json.dumps(a),flush=True)
 (ROOT/"results.json").write_text(json.dumps(records,indent=2))
 if a["missing"] or a["diagnostics"] or a["rc"]!=0:return
 lo,hi=a["vals"]["pre"],a["vals"]["post"]
 gain=(hi-lo)/(4095/4096)
 assert gain>0
 cm=.4+(.4-lo);ref=1.3125/gain
 (ROOT/"calibration.json").write_text(json.dumps(dict(baseline=lo,fullscale=hi,gain=gain,cm=cm,ref=ref),indent=2))
 cases=[(0,4095),(4095,0),(2047,2048),(2048,2047),(1365,2730),(2730,1365),(1,4094),(4094,1)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
  for r in ex.map(lambda z:run((c,t,v,*z[1]),f"retune_{z[0]:03d}",cm,ref),enumerate(cases)):
   records.append(r);print("RETUNE",json.dumps(r),flush=True);(ROOT/"results.json").write_text(json.dumps(records,indent=2))
if __name__=="__main__":main()
