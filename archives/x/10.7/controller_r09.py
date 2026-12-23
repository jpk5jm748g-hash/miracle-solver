#!/usr/bin/env python3
"""Pre-seed Rice admission + triple full-session extraction + R08 release gate.
Reference only: private immutable files, trusted clock and isolated lanes assumed;
software HMAC is computational. No physical reliability/constant-time guarantee.
"""
from controller_r08 import CompressedPolicy,ReleaseGate,header,HDR,create_private,setbit
from controller_r07 import RECORD,safeopen,mac_init,auth_file
from rice_r09 import Code,pack,unpack
from fault_r09 import vote
from dataclasses import dataclass
from pathlib import Path
import hmac,os,subprocess,tempfile,shutil

@dataclass(frozen=True)
class RicePolicy(CompressedPolicy):
    loss_cap:int=2_049_833
    rice_r:int=2
    @property
    def code(self):return Code(self.test_cap,self.loss_cap,self.rice_r)
    @property
    def N(self):return self.n+self.code.width
    def check(self):
        super().check()
        if self.m>=self.N or self.code.width>self.test_cap:raise ValueError('rice policy')

def production_policy():
    return RicePolicy(400_000_000,246_493_879,8,11_529_329,23*86400*5*10**9//3,114_194_305,B=1<<26,test_cap=13_800_000,deadline_tick=1,loss_cap=2_049_833,rice_r=2)

def validate(p,key,sid,i,rec,schedule,tags,out,last):
    rm=mac_init(key,sid,p,i,b'R');sm=mac_init(key,sid,p,i,b'S');A=bytearray((p.n+7)//8);W=bytearray();wins=tests=loss=0
    with safeopen(rec) as f,safeopen(schedule) as s:
        for j in range(p.n):
            b=f.read(RECORD.size);z=s.read(1)
            if len(b)!=RECORD.size or len(z)!=1:raise ValueError('missing record/schedule')
            rm.update(b);sm.update(z);slot,h,sa,sb,oa,ob,v=RECORD.unpack(b);sym=v&7;a=(v>>3)&1;bb=(v>>4)&1
            if v>>5 or sym>4 or z[0]!=sym:raise ValueError('reserved/setting')
            if not (slot<p.horizon_slots and (last is None or slot-last>=p.gate_slots)):raise ValueError('slot order/horizon')
            if not (h<=p.herald_max and p.settings_min<=min(sa,sb) and h+p.uncertainty_ns<min(sa,sb) and sa<=oa<=p.output_max and sb<=ob<=p.output_max):raise ValueError('herald/local deadline')
            if 300*max(0,ob-sa+p.uncertainty_ns,oa-sb+p.uncertainty_ns)>=p.distance_mm:raise ValueError('cross-wing causal bound')
            last=slot;setbit(A,j,a)
            if sym:
                x,y=divmod(sym-1,2);w=int((a^bb)==x*y);tests+=1;wins+=w;loss+=1-w
                if tests<=p.test_cap:W.append(w)
        if f.read(1) or s.read(1):raise ValueError('extra record/schedule')
    if not(hmac.compare_digest(rm.hexdigest(),tags[0]) and hmac.compare_digest(sm.hexdigest(),tags[1])):raise ValueError('authentication failed')
    ok=wins>=p.wins and tests<=p.test_cap and loss<=p.loss_cap
    if ok:
        raw,_=pack(bytes(A),p.n,bytes(W),p.code)
        if unpack(raw,p.n,tests,p.code)!=(bytes(A),bytes(W)):raise ValueError('packing mismatch')
        with create_private(out) as f:f.write(raw);f.flush();os.fsync(f.fileno())
    return ok,last

def stage(p,key,sid,records,schedules,tags,gate,lanes,seed_supplier,tick):
    """All lanes process identical locked raw blocks and common seed.
    lanes = [(executable, partition),...], exact frame match, no partial release.
    Caller controls real deadline, must budget failure of voter/clock/shared inputs.
    """
    p.check()
    if gate.p!=p or gate.sid!=sid or gate.ready or gate.released or len(lanes)!=3:raise ValueError('gate/lanes')
    if not(len(records)==len(schedules)==len(tags)==p.blocks):raise ValueError('block count')
    with tempfile.TemporaryDirectory(prefix='private-r09-',dir=gate.private) as td:
        t=Path(td);ok=True;last=None
        for i in range(p.blocks):
            good,last=validate(p,key,sid,i,records[i],schedules[i],tags[i],t/f'raw{i}',last);ok=ok and good
        if not ok:return False
        seed=seed_supplier(p.N-1)
        if type(seed) is not bytes or len(seed)!=(p.N+6)//8 or ((p.N-1)%8 and seed[-1]>>((p.N-1)%8)):raise ValueError('seed length/padding')
        sp=t/'seed'
        with create_private(sp) as f:f.write(seed);f.flush();os.fsync(f.fileno())
        frames=[];length=(p.m+7)//8
        for j,(exe,B) in enumerate(lanes):
            frame=t/f'lane{j}'
            try:
                with create_private(frame) as w:
                    w.write(header(p,sid,1))
                    for i in range(p.blocks):
                        o=t/f'hash{j}-{i}'
                        subprocess.run([str(exe),'dense',str(p.N),str(p.m),str(B),str(t/f'raw{i}'),str(sp),str(o)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
                        with safeopen(o) as f:
                            if os.fstat(f.fileno()).st_size!=length:raise ValueError('hash size')
                            if p.m%8:
                                f.seek(-1,2)
                                if f.read(1)[0]>>(p.m%8):raise ValueError('padding')
                                f.seek(0)
                            shutil.copyfileobj(f,w,1<<20)
                        o.unlink()
                    w.flush();os.fsync(w.fileno())
                frames.append(frame)
            except (OSError,ValueError,subprocess.CalledProcessError):frames.append(None)
        selected=vote(frames,HDR.size+p.blocks*length)
        if selected is None:return False
        gate.arm(selected,tick);return True
