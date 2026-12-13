#!/usr/bin/env python3
"""Public generic diagnostics: loaded MOS CDAC and regularized converter replay.
All external clock logic, bias and reference supplies remain explicitly ideal.
This benchmark does not contain a private ROM or private circuit design.
"""
import pathlib, subprocess, re, json, hashlib, sys, itertools, concurrent.futures, math
import public_cmos_interface as iface
import public_integrated_v11 as prev
ROOT=pathlib.Path("audit").resolve(); ROOT.mkdir(exist_ok=True)
def loaded_dac(case):
 c,t,v,k0,k1=case
 l=iface.head(c,t,v)+["Vcm cm 0 .4","Vref rs 0 1.3125","Rref rs ref .2","Cref ref 0 100p","Rtop top cm 1e14","Ctop top 0 1.5625f","Cload top 0 2p"]
 p=[("dd","VDD"),("cm","Vcm"),("rs","Vref")]
 p.append(iface.clk(l,"rst",[(0,1),(10,1),(10.2,0)],v))
 l+=iface.tg("reset","top","cm","rst","rstb",2,4)
 for j in range(12):
  b=f"b{j}"
  bit0=(k0>>j)&1;bit1=(k1>>j)&1
  for bit,name,rail in [(1,f"h{j}","ref"),(0,f"l{j}","0")]:
   init=int(bit0==bit);final=int(bit1==bit);at_reset=int(bit==0)
   vals=[(0,at_reset),(11,at_reset),(11.2,0),(12,0),(12.2,init),(140,init),(140.2,0),(141,0),(141.2,final)]
   if init==final:vals=vals[:5]+[(280,init)]
   p.append(iface.clk(l,name,vals,v))
   width=4 if j<8 else (8 if j<10 else 16)
   l+=iface.tg(name+"sw",b,rail,name,name+"b",width,2*width)
  l += [f"Cbit{j} top {b} {100*(2**j)/64}f",f"Rb{j} {b} 0 1e14"]
 met=[("pre","meas tran pre FIND v(top) AT=139n"),("post","meas tran post FIND v(top) AT=279n"),("refmin","meas tran refmin MIN v(ref) FROM=140n TO=280n"),("topmax","meas tran topmax MAX v(top) FROM=140n TO=280n"),("topmin","meas tran topmin MIN v(top) FROM=140n TO=280n")]
 return iface.finish(l,met,p,280,.025)
def repaired(case):
 c,t,v,k,variant=case
 deck,metrics,target,vin=prev.make(c,t,v,k,400)
 # This is an ablation: freeze the trim register at midscale to separate the
 # discontinuous floor-based decoder from the transistor network.
 if variant=="frozen":
  deck=re.sub(r"(?m)^Bword word 0 V=.*$","Bword word 0 V=4096",deck)
 # Smooth finite-impedance encoders in BOTH variants. Explicitly add output
 # capacitance on the driven gates; retain the CMOS stages and MOS switches.
 def soft(m):
  src,node,cmd=m.groups()
  return f"{src} {node}src 0 V=v(dd)*0.5*(1+tanh((v({cmd})-.5)/.08))\nR{node} {node}src {node} 100\nC{node} {node} 0 10f"
 deck=re.sub(r"(?m)^(B\S+lvl) (\S+) 0 V=v\(dd\)\*min\(1,max\(0,\(v\((\w+)\)-\.65\)/\.15\)\)$",soft,deck)
 # The original energy ledger references the original encoder output rather
 # than the source-side node. Correct voltage in each source-power expression.
 enc={m.group(1).lower():m.group(2) for m in re.finditer(r"(?m)^(B\S+lvl) (\S+src) 0 V=",deck)}
 def fix(m):
  lhs,node,source=m.groups()
  return lhs+"-v("+enc.get(source.lower(),node)+")*i("+source+")"
 deck=re.sub(r"(?m)^(let pw\d+ = )-v\(([^)]+)\)\*i\(([^)]+)\)",fix,deck)
 # Non-overlap is a design parameter. It is not an accuracy fix by itself.
 deck=deck.replace(".options method=gear maxord=2 reltol=1e-4 abstol=1e-12 vntol=1e-7",".options method=gear maxord=2 reltol=1e-4 abstol=1e-12 vntol=1e-7 gmin=1e-12")
 # Dynamic trim remains nonsmooth in 'live'. If it fails, preserve the failure.
 return deck,metrics
def run(item):
 kind,i,case=item
 folder=ROOT/f"{kind}_{i:03d}";folder.mkdir(exist_ok=True)
 deck,metrics=loaded_dac(case) if kind=="dac" else repaired(case)
 p=folder/"test.cir";p.write_text(deck)
 try:
  r=subprocess.run(["ngspice","-b",str(p)],cwd=folder,capture_output=True,text=True,timeout=150)
  log=r.stdout+r.stderr
  (folder/"test.log").write_text(log)
  vals={}
  for key in metrics:
   m=re.findall(r"^\s*"+key+r"\s*=\s*([-+0-9.eE]+)",log,re.M|re.I)
   if m:vals[key]=float(m[-1])
  got=None
  if kind=="adc" and all(f"bit{j}" in vals for j in range(12)):
   got=sum((1<<j) for j in range(12) if vals[f"bit{j}"]>.5)
  result=dict(kind=kind,index=i,case=case,rc=r.returncode,vals=vals,code=got,missing=sorted(set(metrics)-set(vals)),diagnostics=[x[:300] for x in log.splitlines() if re.search(r"\b(error|failed|aborted|timestep too small)\b",x,re.I)][:30],deck_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(log.encode()).hexdigest())
 except subprocess.TimeoutExpired as e:
  log=(e.stdout or b"")+(e.stderr or b"");(folder/"test.log").write_bytes(log)
  result=dict(kind=kind,index=i,case=case,error="timeout",deck_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(log).hexdigest())
 return result
def main():
 kind,partition=sys.argv[1],int(sys.argv[2]);c,t,v=[("ss",0,1.62),("tt",27,1.8),("ff",85,1.95)][partition]
 if kind=="dac":cases=[(c,t,v,a,b) for a,b in [(0,4095),(4095,0),(0,2047),(2047,2048),(0,2048),(2048,2047),(1365,2730),(2730,1365)]]
 else:cases=[(c,t,v,k,variant) for k in [2047,3412] for variant in ["frozen","live"]]
 results=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  for result in pool.map(run,[(kind,i,x) for i,x in enumerate(cases)]):
   results.append(result);print("RESULT",json.dumps(result),flush=True)
   (ROOT/"results.json").write_text(json.dumps(results,indent=2))
 print("ATTEMPTED",len(results),"COMPLETE",sum(x.get("rc")==0 and not x.get("missing") and not x.get("diagnostics") for x in results))
if __name__=="__main__":main()
