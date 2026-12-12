#!/usr/bin/env python3
"""Public generic ADC integration candidate: real compact-model signal switches
and capacitive translator; ideal logic/control level commands, bias/guard/reference sources.
No private ROM, no production-layout claims. Prior public calibration is deliberately reused
only as a starting point; its validity under physical loading must be tested.
"""
import pathlib,sys,math,json,subprocess,re,hashlib
from fractions import Fraction
import complete_generic_sar as base
ROOT=pathlib.Path("audit").resolve();ROOT.mkdir(exist_ok=True)
LIB=next(pathlib.Path(".").rglob("sky130.lib.spice")).resolve()
# Slow down phase schedule and allow physical transfer/reset time.
src=pathlib.Path(base.__file__).read_text().replace("T=14; start=30","T=30; start=30").replace("{start+5}n 0.1n 0.1n 4n {T}n","{start+17}n 0.1n 0.1n 7n {T}n").replace("{start+4}n 0.5n 0.5n 5.3n {T}n","{start+16}n 0.5n 0.5n 9n {T}n").replace("{phase}n .05n .05n 12n 1u","{phase}n .05n .05n 27n 1u").replace("{phase+8.3}n","{phase+22.3}n").replace("phase+8.5","phase+22.5")
ns={"__name__":"base_replay"};exec(compile(src,"base_scheduled.py","exec"),ns)
def inv(n,a,b):
 return [f"X{n}n {b} {a} 0 0 sky130_fd_pr__nfet_01v8 W=4 L=.15",f"X{n}p {b} {a} dd dd sky130_fd_pr__pfet_01v8 W=8 L=.15"]
def sw(n,a,b,cmd,wn=4,wp=8):
 # Explicit ideal level encoder -> two CMOS drivers -> physical TG.
 return [f"B{n}lvl {n}raw 0 V=v(dd)*min(1,max(0,(v({cmd})-.65)/.15))"]+inv(n+"a",n+"raw",n+"bar")+inv(n+"b",n+"bar",n+"gate")+[f"X{n}sn {a} {n}gate {b} 0 sky130_fd_pr__nfet_01v8_lvt W={wn} L=.16",f"X{n}sp {a} {n}bar {b} dd sky130_fd_pr__pfet_01v8_lvt W={wp} L=.4"]
def make(c,t,v,k,cap):
 Y={"ss":[.3972413,.5234795,.6497561,.7755882,.9004275,1.02637,1.153408,1.281064,1.409095],"tt":[.3958027,.5220807,.6488104,.7761273,.9010281,1.026991,1.154169,1.2819,1.409898],"ff":[.3959299,.5226083,.6503649,.7779499,.9025072,1.028073,1.154956,1.282562,1.410535]}[c]
 nodes=[(512*i,y-(.4+i/8)) for i,y in enumerate(Y)]
 def cubic(k):
  ix=min(7,int(k//512));start=max(0,min(ix-1,5));a=nodes[start:start+4]
  return sum(y*math.prod((k-z)/(x-z) for z,_ in a if z!=x) for x,y in a)
 cal=[(k,cubic(k)) for k in range(0,4097,64)]
 old,metrics,target,vin=ns["generate"]("cmmos",k,0,c,t,v,lib=LIB,cal=cal)
 pre,ctl=old.split(".control\n",1)
 lines=[]
 for s in pre.splitlines():
  if s.startswith(("Bisosh ","Bisoth ","Bbuffer ","Rbuffer ","Coutload ")):continue
  if re.match(r"^S(reset|hi|lo|tmid|th|tl)",s,re.I):
   name,a,b,cmd,g,model=s.split()
   lines+=sw("p"+name.lower(),a,b,cmd,8,16)
  else:lines.append(s)
 lines+=["Vcmtr cmtr 0 .9",
         "Vtrs trs 0 PULSE(0 1 30n .1n .1n 10n 30n)",
         "Vtro tro 0 PULSE(0 1 30n .1n .1n 11n 30n)",
         "Vtrn trn 0 PULSE(0 1 41.7n .1n .1n 15n 30n)"]
 for gp,bp,old,new in [("shbuf","trbp","th","sh"),("thbuf","trbn","sh","th")]:
  lines+=sw("trr"+gp,gp,"cmtr","trs",2,4)
  lines+=sw("tro"+gp,bp,old,"tro",8,16)+sw("trn"+gp,bp,new,"trn",8,16)
  lines+=[f"Ctr{gp} {gp} {bp} {cap}f",f"Ctrfix{gp} {gp} 0 {cap}f",f"Rtr{gp} {gp} cmtr 1e14",f"Rtr{bp} {bp} cmtr 1e14"]
 # Rebuild source-work ledger from all top-level voltage and B-voltage sources.
 ctl=ctl.replace("FIND v(out)","FIND v(th)")
 mlines=[s for s in ctl.splitlines() if not s.startswith(("let pw","let grossvec","let signvec","meas tran gross","meas tran signed","print ","quit",".endc",".end"))]
 ports=[]
 for s in lines[1:]:
  q=s.split()
  if q and q[0][0].lower() in ("v","b") and len(q)>=4 and q[2]=="0":
   ports.append((q[1],q[0]))
 for i,(node,source) in enumerate(ports):
  mlines.append(f"let pw{i} = -v({node})*i({source})")
  if i==0:mlines+=["let grossvec=(pw0+abs(pw0))/2","let signvec=pw0"]
  else:mlines += [f"let grossvec=grossvec+(pw{i}+abs(pw{i}))/2",f"let signvec=signvec+pw{i}"]
 horizon=402
 mlines += [f"meas tran gross INTEG grossvec FROM=0 TO={horizon}n",f"meas tran signed INTEG signvec FROM=0 TO={horizon}n","print "+" ".join(metrics),"quit",".endc",".end"]
 return "\n".join(lines+[".control"]+mlines)+"\n",metrics,target,vin
def main():
 i=int(sys.argv[1]);c,t,v=[("ss",0,1.62),("tt",27,1.8),("ff",85,1.95)][i]
 records=[]
 for k in [2047,3412]:
  p=ROOT/f"integrated_{k}";p.mkdir(exist_ok=True);deck,metrics,target,vin=make(c,t,v,k,400)
  f=p/"test.cir";f.write_text(deck)
  try:
   r=subprocess.run(["ngspice","-b",str(f)],cwd=p,capture_output=True,text=True,timeout=150);s=r.stdout+r.stderr;(p/"test.log").write_text(s)
   vals={}
   for key in metrics:
    m=re.findall(r"^\s*"+key+r"\s*=\s*([-+0-9.eE]+)",s,re.M|re.I)
    if m:vals[key]=float(m[-1])
   got=sum((1<<j) for j in range(12) if vals.get(f"bit{j}",0)>.5) if all(f"bit{j}" in vals for j in range(12)) else None
   out=dict(corner=c,k=k,code=got,rc=r.returncode,vals=vals,target=target,vin=vin,missing=sorted(set(metrics)-vals.keys()),diagnostics=[x[:250] for x in s.splitlines() if re.search(r"\b(error|failed|aborted|timestep too small)\b",x,re.I)][:20],deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(s.encode()).hexdigest())
  except subprocess.TimeoutExpired as e:
   s=(e.stdout or b"")+(e.stderr or b"");(p/"test.log").write_bytes(s)
   out=dict(corner=c,k=k,error="timeout",deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(s).hexdigest())
  records.append(out);print("RESULT",json.dumps(out),flush=True);(ROOT/"results.json").write_text(json.dumps(records,indent=2))
if __name__=="__main__":main()
