#!/usr/bin/env python3
"""Public standard switched-capacitor SAR loop with passive split main and trim banks.
Ideal switch-control and buffer macros; optional public compact-model front end.
No private calibration ROM or unpublished manuscript. All voltage sources explicit.
"""
import pathlib, math, json, re, subprocess, sys, itertools, hashlib
from fractions import Fraction as F
import os
OUT=pathlib.Path("audit").resolve(); OUT.mkdir(exist_ok=True)
# generic nominal capacitances, fF: exact four-top-node charge solve
CM=F(6400); CF=F(1280); CT=F(100)
DEN=CM*CF+CT*(CM+CF)
A=CM*(CF+CT)/DEN
B=CT*CF/DEN
REF=1/A
STEP=B/8192
def num(x):return f"{float(x):.16g}"
def generate(kind,code,trim,corner="tt",temp=27,dd=1.8,lib=None,cal=None):
    # codes are only input stimuli/expectations, never passed to ADC decisions.
    dacmode=kind=="dac"; mos=kind in ("mos","calmos","cmmos")
    T=14; start=30; end=start+12*T+12; final=end-2
    fine_scale=F(8,5) if kind=="cmmos" else F(1)
    local_step=STEP*fine_scale
    offset=local_step*trim
    vin=F(2,5)+F(2*code+1,8192)+offset
    lines=["Generic closed-loop 12-bit SAR / split-capacitor DAC",f".temp {temp}",
        (".options method=gear maxord=2 reltol=1e-4 abstol=1e-12 vntol=1e-7" if mos else ".options reltol=2e-6 abstol=1e-13 vntol=1e-8"),
        "Vcm cm 0 0.4", "Vone one 0 1", f"Vmid mid 0 {float(fine_scale/2)}",
        f"Vreference src_ref 0 {num(REF)}","Rreference src_ref ref 0.05","Creference ref 0 100p",
        f"Vfine src_trim 0 {float(fine_scale)}","Rtrimref src_trim tr 0.05","Ctrimref tr 0 100p",
        f"Vinput src_in 0 PWL(0 0.4 1n 0.4 1.05n {num(vin)})","Rinput src_in vin 50",
        ".model SWX SW(Ron=100 Roff=1e15 Vt=0.5 Vh=0.03)",
        ".model SWM SW(Ron=10 Roff=1e15 Vt=0.5 Vh=0.03)",
        "Vtrack track 0 PWL(0 1 20n 1 20.05n 0)",
        "Vclear clear 0 PWL(0 1 21n 1 21.05n 0)",
        "Vtrimset ts 0 PWL(0 0 22n 0 22.05n 1)",
        "Chold sh 0 10p","Rhold sh cm 1e15",
        "Coutload out 0 2p","Bbuffer drive 0 V=v(th)","Rbuffer drive out 20",
        "Cmainbridge th mf "+num(F(6400,63))+"f","Cmaindummy mf 0 100f",
        "Ccouple th tf 100f","Ctrimbridge tf tg "+num(F(2560,127))+"f",
        "Rth th cm 1e15","Rmf mf cm 1e15","Rtf tf cm 1e15","Rtg tg cm 1e15"]
    ports=[("cm","Vcm"),("one","Vone"),("mid","Vmid"),("src_ref","Vreference"),("src_trim","Vfine"),("src_in","Vinput"),("track","Vtrack"),("clear","Vclear"),("ts","Vtrimset"),("drive","Bbuffer")]
    for n in ["th","mf","tf","tg"]:lines.append(f"Sreset{n} {n} cm clear 0 SWM")
    if mos:
        lines.append(f'.lib "{lib}" {corner}')
        lines += [f"Vdd dd 0 {dd}", "Vlo vl 0 .05",f"Vhi vh 0 {dd-.08}",
                  f"Vtgclk tg_src 0 PWL(0 {dd} 20n {dd} 20.1n 0)",f"Vtgclkb tgb_src 0 PWL(0 0 20n 0 20.1n {dd})","Rtgc tg_src tgclk 10","Rtgcb tgb_src tgclkb 10"]
        ports += [("dd","Vdd"),("vl","Vlo"),("vh","Vhi"),("tg_src","Vtgclk"),("tgb_src","Vtgclkb")]
        # Ordinary low-Vt transmission-gate bank and complementary dummy bank.
        for j in range(16):
            lines += [f"Xsn{j} vin tgclk sh 0 sky130_fd_pr__nfet_01v8_lvt W=10 L=.16",
                      f"Xsp{j} vin tgclkb sh dd sky130_fd_pr__pfet_01v8_lvt W=20 L=.4",
                      f"Xdn{j} sh tgclkb sh 0 sky130_fd_pr__nfet_01v8_lvt W=5.6 L=.16",
                      f"Xdp{j} sh tgclk sh dd sky130_fd_pr__pfet_01v8_lvt W=11.2 L=.4"]
        # Independent precharge/evaluation clocks; edges have nonzero slew.
        lines += [f"Veval ev 0 PULSE(0 {dd} {start+5}n 0.1n 0.1n 4n {T}n)",
                  f"Vpre pr 0 PULSE(0 {dd} {start+4}n 0.5n 0.5n 5.3n {T}n)",
                  "Xtail tail ev vl 0 sky130_fd_pr__nfet_01v8 W=16 L=.15",
                  "Xin1 x "+("shbuf" if cal else "sh")+" tail 0 sky130_fd_pr__nfet_01v8 W=8 L=.15",
                  "Xin2 y "+("thbuf" if cal else "th")+" tail 0 sky130_fd_pr__nfet_01v8 W=8 L=.15",
                  "Xn1 op on x 0 sky130_fd_pr__nfet_01v8 W=8 L=.15",
                  "Xn2 on op y 0 sky130_fd_pr__nfet_01v8 W=8 L=.15",
                  "Xp1 op on vh dd sky130_fd_pr__pfet_01v8 W=16 L=.15",
                  "Xp2 on op vh dd sky130_fd_pr__pfet_01v8 W=16 L=.15",
                  "Xrx x pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15",
                  "Xry y pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15",
                  "Xrp op pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15",
                  "Xrn on pr vh dd sky130_fd_pr__pfet_01v8 W=8 L=.15",
                  "Cop op 0 12f","Con on 0 12f"]
        for n in ["x","y","op","on"]:lines += [f"Ru{n} {n} vh 150k",f"Rd{n} {n} vl 150k"]
        lines += ["Bdiff diff 0 V=v(on)-v(op)"]
        ports += [("ev","Veval"),("pr","Vpre"),("diff","Bdiff")]
        if cal:
            if kind=="cmmos":
                lines += ["Bisosh shbuf 0 V=0.9+0.5*(v(sh)-v(th))","Bisoth thbuf 0 V=0.9-0.5*(v(sh)-v(th))"]
                ports += [("shbuf","Bisosh"),("thbuf","Bisoth")]
            else:
                lines += ["Eisosh shbuf 0 sh 0 1","Eisoth thbuf 0 th 0 1"]
                ports += [("shbuf","Eisosh"),("thbuf","Eisoth")]
    else:
        lines += ["Ssample vin sh track 0 SWX","Bdiff diff 0 V=v(sh)-v(th)"]
        ports += [("diff","Bdiff")]
    lines += [("Bdecision decision 0 V=0.5*(1+tanh(v(diff)/0.01))" if mos else "Bdecision decision 0 V=0.5*(1+tanh(v(diff)/0.000001))"),
              "Rdecision decision cmp 100","Cdecision cmp 0 10f"]
    ports.append(("decision","Bdecision"))
    # C weights at main th/mf: 6-bit binary groups per segment, equivalent to 64*100 fF.
    # In the ADC loop each trial is decided by the current analog threshold. DAC mode bypasses it.
    for j in range(12):
        phase=start+(11-j)*T
        if dacmode:
            val=(code>>j)&1
            lines += [f"Vext{j} ctl{j} 0 PWL(0 0 25n 0 25.05n {val})"]
            ports.append((f"ctl{j}",f"Vext{j}"))
        else:
            lines += [f"Vtrial{j} trial{j} 0 PULSE(0 1 {phase}n .05n .05n 12n 1u)",
                      f"Vcap{j} cap{j} 0 PULSE(0 1 {phase+8.3}n .03n .03n .4n 1u)",
                      f"Cmem{j} mem{j} 0 10f",f"Rmem{j} mem{j} 0 1e15",
                      f"Sclr{j} mem{j} 0 clear 0 SWM",f"Sbit{j} mem{j} cmp cap{j} 0 SWM",
                      f"Bctl{j} ctl{j} 0 V=max(v(mem{j}),v(trial{j}))"]
            ports += [(f"trial{j}",f"Vtrial{j}"),(f"cap{j}",f"Vcap{j}"),(f"ctl{j}",f"Bctl{j}")]
        lines += [f"Bnot{j} nctl{j} 0 V=1-v(ctl{j})",
                  f"Shi{j} b{j} ref ctl{j} 0 SWX", f"Slo{j} b{j} 0 nctl{j} 0 SWX",
                  f"Cbit{j} {'th' if j>=6 else 'mf'} b{j} {100*(2**(j%6))}f"]
        ports.append((f"nctl{j}",f"Bnot{j}"))
    # Centered 6+7 trim; independent input calibration command.
    d=4096+trim; assert 0<=d<8192
    if cal:
        cmd="+".join(f"{2**j}*v(ctl{j})" for j in range(12))
        points=",".join(f"{k},{e:.12g}" for k,e in cal)
        lines += [f"Bcode rawcode 0 V={cmd}",f"Bcorr corr 0 V=pwl(v(rawcode),{points})",f"Bword word 0 V=min(8191,max(0,floor(4096.5+v(corr)/{num(local_step)})))"]
        ports += [("rawcode","Bcode"),("corr","Bcorr"),("word","Bword")]
    for j in range(14):
        w=1<<(j%7) if j<7 else 1<<(j-7) if j<13 else 1
        n="tg" if j<7 or j==13 else "tf"
        bit=(d>>j)&1 if j<13 else 0
        expr=(f"(floor(v(word)/{2**j})-2*floor(v(word)/{2**(j+1)}))" if cal and j<13 else str(bit))
        lines += [f"Btr{j} tc{j} 0 V={expr}*v(ts)",f"Btn{j} tn{j} 0 V=(1-{expr})*v(ts)",
                  f"Stmid{j} tb{j} mid clear 0 SWX", f"Sth{j} tb{j} tr tc{j} 0 SWX",
                  f"Stl{j} tb{j} 0 tn{j} 0 SWX",f"Ct{j} {n} tb{j} {20*w}f"]
        ports += [(f"tc{j}",f"Btr{j}"),(f"tn{j}",f"Btn{j}")]
    # ensure trim nodes have a finite path during non-overlap
    for j in range(14):lines.append(f"Rtb{j} tb{j} mid 1e15")
    step=10 if mos else 20
    lines += [".control","set numdgt=12",f"tran {step}p {end}n 0 {step}p"]
    metrics=["held","threshold","output","refmin","gross","signed"]
    lines += [f"meas tran held FIND v(sh) AT={final}n",f"meas tran threshold FIND v(th) AT={final}n",
              f"meas tran output FIND v(out) AT={final}n",f"meas tran refmin MIN v(ref) FROM=22n TO={end}n"]
    if not dacmode:
        for j in range(12):
            phase=start+(11-j)*T
            for name,node,at in [(f"bit{j}",f"mem{j}",final),(f"margin{j}","diff",phase+8.5)]:
                metrics.append(name); lines.append(f"meas tran {name} FIND v({node}) AT={at}n")
    # All explicit voltage-source ports. Zero control-port loading is a model limitation.
    for k,(node,src) in enumerate(ports):
        lines.append(f"let pw{k} = -v({node})*i({src})")
        if k==0:lines += ["let grossvec=(pw0+abs(pw0))/2","let signvec=pw0"]
        else:lines += [f"let grossvec=grossvec+(pw{k}+abs(pw{k}))/2",f"let signvec=signvec+pw{k}"]
    lines += [f"meas tran gross INTEG grossvec FROM=0 TO={end}n",
              f"meas tran signed INTEG signvec FROM=0 TO={end}n","print "+" ".join(metrics),"quit",".endc",".end"]
    if cal:
        for (ka,ea),(kb,eb) in zip(cal[:-1],cal[1:]):
            if ka<=code<=kb:
                correction=ea+(eb-ea)*(code-ka)/(kb-ka);break
        wi=max(-4096,min(4095,math.floor(correction/float(local_step)+.5)))
        target=float(F(2,5)+F(code,4096)+wi*local_step)
    else:target=float(F(2,5)+F(code,4096)+offset)
    return "\n".join(lines)+"\n",metrics,target,float(vin)
def run_case(case,lib,cal=None):
    kind,code,trim,*extra=case
    deck,metrics,target,vin=generate(kind,code,trim,*extra,lib=lib,cal=cal)
    name=kind+"_"+str(code)+"_"+str(trim)+("_"+str(extra[0]) if extra else "")
    folder=OUT/name;folder.mkdir(exist_ok=True)
    f=folder/"test.cir";f.write_text(deck)
    try:
        p=subprocess.run(["ngspice","-b",str(f)],cwd=folder,capture_output=True,text=True,timeout=120)
        s=p.stdout+p.stderr;(folder/"test.log").write_text(s)
        vals={}
        for k in metrics:
            ms=re.findall(r"^\s*"+k+r"\s*=\s*([-+0-9.eE]+)",s,re.M|re.I)
            if ms:vals[k]=float(ms[-1])
        missing=sorted(set(metrics)-vals.keys())
        got=None if kind=="dac" or any(f"bit{j}" not in vals for j in range(12)) else sum((1<<j) for j in range(12) if vals[f"bit{j}"]>.5)
        err=vals.get("output",math.nan)-target
        min_margin=None if kind=="dac" else min([abs(vals.get(f"margin{j}",math.nan)) for j in range(12)])
        return dict(case=case,target=target,vin=vin,rc=p.returncode,values=vals,missing=missing,code=got,dac_error_V=err,min_decision_margin_V=min_margin,code_pass=got==code if kind!="dac" else None,output_pass=abs(err)<=1/8192,deck_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(s.encode()).hexdigest(),diagnostics=[x[:300] for x in s.splitlines() if re.search(r"\b(error|failed|fatal|aborted|timestep too small)\b",x,re.I)][:40])
    except Exception as e:
        return dict(case=case,error=repr(e))
def calibrate(c,t,dd,lib):
    cal=[]; records=[]
    for k in range(0,4097,512):
        x=.4+k/4096
        lines=["Public isolated sampler calibration",f'.lib "{lib}" {c}',f".temp {t}",".options method=gear reltol=1e-5 abstol=1e-13 vntol=1e-8",
        f"Vdd dd 0 {dd}",f"Vin src 0 PWL(0 .4 1n .4 1.05n {x})","Rin src vin 50",
        f"Vtgclk tg_src 0 PWL(0 {dd} 20n {dd} 20.1n 0)",f"Vtgclkb tgb_src 0 PWL(0 0 20n 0 20.1n {dd})","Rtgc tg_src tgclk 10","Rtgcb tgb_src tgclkb 10","Chold sh 0 10p","Rhold sh 0 1e15"]
        for j in range(16):
            lines += [f"Xsn{j} vin tgclk sh 0 sky130_fd_pr__nfet_01v8_lvt W=10 L=.16",
                      f"Xsp{j} vin tgclkb sh dd sky130_fd_pr__pfet_01v8_lvt W=20 L=.4",
                      f"Xdn{j} sh tgclkb sh 0 sky130_fd_pr__nfet_01v8_lvt W=5.6 L=.16",
                      f"Xdp{j} sh tgclk sh dd sky130_fd_pr__pfet_01v8_lvt W=11.2 L=.4"]
        lines += [".control","set numdgt=12","tran 20p 210n 0 20p","meas tran early FIND v(sh) AT=25n","meas tran held FIND v(sh) AT=208n","print early held","quit",".endc",".end"]
        folder=OUT/("cal_"+c+"_"+str(k));folder.mkdir(exist_ok=True);p=folder/"test.cir";p.write_text("\n".join(lines)+"\n")
        r=subprocess.run(["ngspice","-b",str(p)],cwd=folder,capture_output=True,text=True,timeout=120)
        z=r.stdout+r.stderr;(folder/"test.log").write_text(z)
        vals={}
        for key in ["early","held"]:
            ms=re.findall(r"^\s*"+key+r"\s*=\s*([-+0-9.eE]+)",z,re.M|re.I)
            if ms:vals[key]=float(ms[-1])
        records.append(dict(code=k,corner=c,vin=x,rc=r.returncode,vals=vals,deck_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),log_sha256=hashlib.sha256(z.encode()).hexdigest()))
        print("CAL",records[-1],flush=True)
        if len(vals)!=2:break
        cal.append((k,vals["held"]-x))
    (OUT/"calibration.json").write_text(json.dumps(records,indent=2))
    return cal if len(cal)==9 else None
def main():
    mode=sys.argv[1]
    lib=next(pathlib.Path(".").rglob("sky130.lib.spice"),None)
    if lib:lib=lib.resolve()
    if mode.startswith("cm"):
        c,t,v={"cm0":("ss",0,1.62),"cm1":("tt",27,1.8),"cm2":("ff",85,1.95)}[mode]
        # Prior public calibration, run 47065797839. No private ROM or held-out evaluation point used.
        Y={"ss":[.3972413,.5234795,.6497561,.7755882,.9004275,1.02637,1.153408,1.281064,1.409095],
           "tt":[.3958027,.5220807,.6488104,.7761273,.9010281,1.026991,1.154169,1.2819,1.409898],
           "ff":[.3959299,.5226083,.6503649,.7779499,.9025072,1.028073,1.154956,1.282562,1.410535]}[c]
        nodes=[(512*i,y-(.4+i/8)) for i,y in enumerate(Y)]
        def cubic(k):
            ix=min(7,int(k//512));start=max(0,min(ix-1,5));a=nodes[start:start+4]
            return sum(y*math.prod((k-z)/(x-z) for z,_ in a if z!=x) for x,y in a)
        cal=[(k,cubic(k)) for k in range(0,4097,64)]
        (OUT/"calibration_used.json").write_text(json.dumps({"source_run":47065797839,"nodes":nodes,"pwl":cal},indent=2))
        results=[]
        for k in [683,1023,2047,3412,4094]:
            r=run_case(("cmmos",k,0,c,t,v),lib,cal);results.append(r);print("RESULT",json.dumps(r),flush=True);(OUT/"results.json").write_text(json.dumps(results,indent=2))
        return
    if mode.startswith("cal"):
        c,t,v={"cal0":("ss",0,1.62),"cal1":("tt",27,1.8),"cal2":("ff",85,1.95)}[mode]
        cal=calibrate(c,t,v,lib)
        if not cal:print("CALIBRATION FAILED");return
        results=[]
        for k in [683,2047,3412]:
            r=run_case(("calmos",k,0,c,t,v),lib,cal);results.append(r);print("RESULT",json.dumps(r),flush=True);(OUT/"results.json").write_text(json.dumps(results,indent=2))
        return
    cases={
      "linear":[("linear",k,t) for k,t in [(0,0),(1,0),(511,256),(2047,-256),(2048,0),(2730,128),(4094,0),(4095,0)]],
      "dac":[("dac",k,t) for k,t in [(0,0),(1,0),(2047,-512),(2048,512),(2730,0),(4095,0)]],
      "mos":[("mos",k,0,c,t,v) for k,c,t,v in [(2047,"tt",27,1.8),(2730,"ss",0,1.62),(1365,"ff",85,1.95)]]
    }[mode]
    results=[]
    for case in cases:
        r=run_case(case,lib);results.append(r);print("RESULT",json.dumps(r),flush=True)
        (OUT/"results.json").write_text(json.dumps(results,indent=2))
    print("FINISHED",len(results),flush=True)
if __name__=="__main__":main()
