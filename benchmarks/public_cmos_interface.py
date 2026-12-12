#!/usr/bin/env python3
"""Public standard CMOS switch, charge redistribution interface, and OTA benchmark.
The supply/reference/clock inputs remain external. This is not a foundry signoff.
"""
import sys, pathlib, subprocess, re, json, hashlib, itertools, concurrent.futures, math
ROOT=pathlib.Path("audit").resolve();ROOT.mkdir(exist_ok=True)
LIB=next(pathlib.Path(".").rglob("sky130.lib.spice")).resolve()
def head(c,t,v):
 return [f"Public generic MOS benchmark",f'.lib "{LIB}" {c}',f".temp {t}",".options method=gear maxord=2 reltol=1e-5 abstol=1e-13 vntol=1e-8",f"VDD dd 0 {v}"]
def inv(name,a,b,wn=2,wp=4):
 return [f"X{name}n {b} {a} 0 0 sky130_fd_pr__nfet_01v8 W={wn} L=.15",f"X{name}p {b} {a} dd dd sky130_fd_pr__pfet_01v8 W={wp} L=.15"]
def tg(name,a,b,g,gb,wn=2,wp=4):
 return [f"X{name}n {a} {g} {b} 0 sky130_fd_pr__nfet_01v8_lvt W={wn} L=.16",f"X{name}p {a} {gb} {b} dd sky130_fd_pr__pfet_01v8_lvt W={wp} L=.4"]
def clk(lines,name,vals,v):
 # ideal external input clock drives two CMOS stages; actual gate loads are on the inverters.
 src=name+"in"
 lines += [f"V{name} {src} 0 PWL("+ " ".join(f"{t}n {v*b}" for t,b in vals)+")"]
 lines += inv(name+"a",src,name+"b",4,8)+inv(name+"c",name+"b",name,8,16)
 return (src,"V"+name)
def finish(lines,metrics,ports,horizon,step=.01):
 lines+=[".control","set numdgt=12",f"tran {step}n {horizon}n 0 {step}n"]
 for i,(node,src) in enumerate(ports):
  lines.append(f"let pw{i}=-v({node})*i({src})")
  if i==0:lines += ["let gross=(pw0+abs(pw0))/2","let net=pw0"]
  else:lines += [f"let gross=gross+(pw{i}+abs(pw{i}))/2",f"let net=net+pw{i}"]
 lines += [f"meas tran grossj INTEG gross FROM=0 TO={horizon}n",f"meas tran netj INTEG net FROM=0 TO={horizon}n"]
 lines += [command for _,command in metrics]
 names=["grossj","netj"]+[name for name,_ in metrics]
 lines += ["print "+" ".join(names),"quit",".endc",".end"]
 return "\n".join(lines)+"\n",names
def dac(case):
 c,t,v,k0,k1=case
 l=head(c,t,v)+["Vcm cm 0 .4","Vref rs 0 1","Rref rs ref .2","Cref ref 0 100p","Rtop top cm 1e14","Ctop top 0 1.5625f"]
 p=[("dd","VDD"),("cm","Vcm"),("rs","Vref")]
 p.append(clk(l,"rst",[(0,1),(4,1),(4.1,0)],v))
 l+=tg("reset","top","cm","rst","rstb",2,4)
 # Physical CMOS driver+TG per bottom rail; deliberate 300 ps break before make.
 for j in range(12):
  b=f"b{j}"
  bit0=(k0>>j)&1;bit1=(k1>>j)&1
  for bit,name,rail in [(1,f"h{j}","ref"),(0,f"l{j}","0")]:
   init=int(bit0==bit); final=int(bit1==bit)
   at_reset=int(bit==0)
   vals=[(0,at_reset),(4.8,at_reset),(4.9,0),(5.2,0),(5.3,init),(14.9,init),(15,0),(15.3,0),(15.4,final)]
   if init==final: vals=vals[:6]+[(40,init)]
   p.append(clk(l,name,vals,v))
   l+=tg(name+"sw",b,rail,name,name+"b",4,8)
  l+=[f"Cbit{j} top {b} {100*(2**j)/64}f",f"Rb{j} {b} 0 1e14"]
 # Cap sum + 100f dummy: use measured differential, nominal scale follows exact capacitance.
 met=[("pre","meas tran pre FIND v(top) AT=14.8n"),("post","meas tran post FIND v(top) AT=39n"),("refmin","meas tran refmin MIN v(ref) FROM=14n TO=40n"),("topmax","meas tran topmax MAX v(top) FROM=14n TO=40n"),("topmin","meas tran topmin MIN v(top) FROM=14n TO=40n")]
 return finish(l,met,p,40)
def translate(case):
 c,t,v,cm,d,cap,H=case
 a=cm+d/2;b=cm-d/2
 l=head(c,t,v)+[f"Vip ip0 0 {a}",f"Vin in0 0 {b}","Rip ip0 ips 50","Rin in0 ins 50",f"Chp ip 0 {H}p",f"Chn inn 0 {H}p","Rhp ip 0 1e14","Rhn inn 0 1e14","Vcm cm 0 .9","Vlo vl 0 .05",f"Vhi vh 0 {v-.08}"]
 p=[("dd","VDD"),("ip0","Vip"),("in0","Vin"),("cm","Vcm"),("vl","Vlo"),("vh","Vhi")]
 p.append(clk(l,"track",[(0,1),(3.4,1),(3.5,0)],v))
 l += tg("trackp","ips","ip","track","trackb",10,20)+tg("trackn","ins","inn","track","trackb",10,20)
 p.append(clk(l,"rst",[(0,1),(3,1),(3.1,0)],v))
 p.append(clk(l,"old",[(0,1),(4,1),(4.1,0)],v))
 p.append(clk(l,"new",[(0,0),(4.4,0),(4.5,1)],v))
 for node,bot,old,new in [("gp","bp","inn","ip"),("gn","bn","ip","inn")]:
  l += tg("reset"+node,node,"cm","rst","rstb",2,4)
  l += tg("old"+node,bot,old,"old","oldb",4,8)+tg("new"+node,bot,new,"new","newb",4,8)
  l += [f"Ccouple{node} {node} {bot} {cap}f",f"Cfix{node} {node} 0 {cap}f",f"Rleak{node} {node} cm 1e14",f"Rb{node} {bot} cm 1e14"]
 p.append(clk(l,"ev",[(0,0),(10,0),(10.15,1),(15,1),(15.15,0)],v))
 # precharge PMOS gates active low, separate clock from evaluation.
 p.append(clk(l,"pr",[(0,0),(9,0),(9.5,1),(15.5,1),(16,0)],v))
 l += ["Xtail tail ev vl 0 sky130_fd_pr__nfet_01v8 W=16 L=.15","Xin1 x gp tail 0 sky130_fd_pr__nfet_01v8 W=8 L=.15","Xin2 y gn tail 0 sky130_fd_pr__nfet_01v8 W=8 L=.15",
       "Xn1 op on x 0 sky130_fd_pr__nfet_01v8 W=8 L=.15","Xn2 on op y 0 sky130_fd_pr__nfet_01v8 W=8 L=.15","Xp1 op on vh dd sky130_fd_pr__pfet_01v8 W=16 L=.15","Xp2 on op vh dd sky130_fd_pr__pfet_01v8 W=16 L=.15",
       "Xrx x pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15","Xry y pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15","Xrp op pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15","Xrn on pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15","Cop op 0 12f","Con on 0 12f"]
 for n in ["x","y","op","on"]:l += [f"Ru{n} {n} vh 150k",f"Rd{n} {n} vl 150k"]
 met=[(name,f"meas tran {name} FIND v({node}) AT={at}n") for name,node,at in [("gp0","gp",9),("gn0","gn",9),("gp1","gp",13),("gn1","gn",13),("op1","op",14.8),("on1","on",14.8),("heldp","ip",9),("heldn","inn",9),("heldp2","ip",13),("heldn2","inn",13)]]
 for n in ["gp","gn","op","on","x","y","tail"]:
  met += [(n+"min",f"meas tran {n}min MIN v({n}) FROM=8n TO=16n"),(n+"max",f"meas tran {n}max MAX v({n}) FROM=8n TO=16n")]
 return finish(l,met,p,18)
def ota(case):
 c,t,v,a,b=case
 l=head(c,t,v)+[f"VIN in 0 PWL(0 {a} 10n {a} 10.1n {b})","IBN dd nb 0.00002","IBP pb 0 0.00005",
  "Xnb nb nb 0 0 sky130_fd_pr__nfet_01v8 W=4 L=.5","Xpb pb pb dd dd sky130_fd_pr__pfet_01v8 W=10 L=.5",
  "Xtail tail nb 0 0 sky130_fd_pr__nfet_01v8 W=8 L=.5",
  "X1 n1 out tail 0 sky130_fd_pr__nfet_01v8_lvt W=10 L=.16","X2 n2 in tail 0 sky130_fd_pr__nfet_01v8_lvt W=10 L=.16",
  "X3 n1 n1 dd dd sky130_fd_pr__pfet_01v8 W=10 L=.5","X4 n2 n1 dd dd sky130_fd_pr__pfet_01v8 W=10 L=.5",
  "X5 out n2 0 0 sky130_fd_pr__nfet_01v8 W=20 L=.5","X6 out pb dd dd sky130_fd_pr__pfet_01v8 W=20 L=.5",
  "Cc n2 cc 1p","Rc cc out 2k","Cload out 0 2p","Rload out 0 1e9"]
 met=[("pre","meas tran pre FIND v(out) AT=9n"),("post","meas tran post FIND v(out) AT=299n"),("outmin","meas tran outmin MIN v(out) FROM=10n TO=300n"),("outmax","meas tran outmax MAX v(out) FROM=10n TO=300n"),("ibnv","meas tran ibnv FIND v(nb) AT=299n"),("ibpv","meas tran ibpv FIND v(pb) AT=299n")]
 # Current sources are included in dd supply current; externally ideal bias generation remains.
 return finish(l,met,[("dd","VDD"),("in","VIN")],300,.05)
def run(z):
 kind,i,case=z;folder=ROOT/f"{kind}_{i:03d}";folder.mkdir(exist_ok=True);deck,metrics={"dac":dac,"translate":translate,"ota":ota}[kind](case);f=folder/"test.cir";f.write_text(deck)
 try:
  r=subprocess.run(["ngspice","-b",str(f)],cwd=folder,capture_output=True,text=True,timeout=90)
  log=r.stdout+r.stderr;(folder/"test.log").write_text(log)
  vals={}
  for k in metrics:
   m=re.findall(r"^\s*"+k+r"\s*=\s*([-+0-9.eE]+)",log,re.M|re.I)
   if m: vals[k]=float(m[-1])
  result=dict(kind=kind,index=i,case=case,rc=r.returncode,values=vals,missing=sorted(set(metrics)-set(vals)),diagnostics=[x[:250] for x in log.splitlines() if re.search(r"error|failed|aborted|timestep too small",x,re.I)][:20],deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(log.encode()).hexdigest())
  return result
 except Exception as e:return dict(kind=kind,index=i,case=case,error=repr(e),deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest())
def main():
 kind,partition=sys.argv[1],int(sys.argv[2]); c,t,v=[("ss",0,1.62),("tt",27,1.8),("ff",85,1.95)][partition]
 if kind=="dac": cases=[(c,t,v,a,b) for a,b in [(0,1),(2047,2048),(4095,0),(0,4095)]]
 elif kind=="translate":cases=[(c,t,v,cm,d,cap,H) for cm,d,cap,H in [(.45,122.07e-6,400,10),(.9,122.07e-6,400,10),(1.35,122.07e-6,400,10),(.9,-122.07e-6,400,10),(.9,30e-6,400,10),(.9,-30e-6,400,10),(.9,122.07e-6,2000,10),(.9,122.07e-6,4000,100)]]
 else:cases=[(c,t,v,a,b) for a,b in [(.9,.95),(.4,.9),(.9,1.4),(1.4,.4)]]
 results=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
  for r in ex.map(run,[(kind,i,c) for i,c in enumerate(cases)]):
   results.append(r);print("RESULT",json.dumps(r),flush=True)
   (ROOT/"results.json").write_text(json.dumps(results,indent=2))
 print("CASES",len(results),"complete",sum(x.get("rc")==0 and not x.get("missing") and not x.get("diagnostics") for x in results),flush=True)
if __name__=="__main__":main()
