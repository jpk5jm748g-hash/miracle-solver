#!/usr/bin/env python3
"""Private acquisition -> compressed score-preserving input -> delayed seed ->
pre-staged fixed-length pass/abort envelopes -> trusted logical release tick.
Reference implementation only. Caller must enforce real clock, isolation, authentic
logger and independent setting/extractor seeds. Post-seed failure needs a proof or
an independently justified worst-case mass bound; exceptions are not such a proof.
"""
from dataclasses import dataclass
from pathlib import Path
from hashlib import sha256
import os, hmac, struct, subprocess, tempfile, shutil, stat, re, json
from controller_r07 import Policy, RECORD, safeopen, mac_init, auth_file, claim
# Inherited Policy.digest hashes all dataclass fields, including the new ones.
@dataclass(frozen=True)
class CompressedPolicy(Policy):
    test_cap:int=4_700_000
    deadline_tick:int=1
    def check(self):
        super().check()
        if not (self.wins<=self.test_cap<=self.n and self.m<self.n+self.test_cap and self.deadline_tick>0 and self.B<=1<<28):raise ValueError('compressed policy')
    @property
    def N(self):return self.n+self.test_cap

def production_policy():
    return CompressedPolicy(10**8,49_797_671,32,3_933_274,23*86400*5*10**9//3,36_751_983,test_cap=4_700_000,deadline_tick=1)

def setbit(buf,j,b):
    if b:buf[j//8]|=1<<(j%8)

def validate_compress(p,key,sid,i,record,schedule,tags,out,last):
    rm=mac_init(key,sid,p,i,b'R');sm=mac_init(key,sid,p,i,b'S');wins=tests=0
    data=bytearray((p.N+7)//8)
    with safeopen(record) as f,safeopen(schedule) as s:
        for j in range(p.n):
            b=f.read(RECORD.size);z=s.read(1)
            if len(b)!=RECORD.size or len(z)!=1:raise ValueError('missing record/schedule')
            rm.update(b);sm.update(z);slot,h,sa,sb,oa,ob,v=RECORD.unpack(b);sym=v&7;a=(v>>3)&1;bb=(v>>4)&1
            if v>>5 or sym>4 or z[0]!=sym:raise ValueError('reserved/setting')
            if not (slot<p.horizon_slots and (last is None or slot-last>=p.gate_slots)):raise ValueError('slot order/horizon')
            if not (h<=p.herald_max and p.settings_min<=min(sa,sb) and h+p.uncertainty_ns<min(sa,sb) and sa<=oa<=p.output_max and sb<=ob<=p.output_max):raise ValueError('herald/local deadline')
            if 300*max(0,ob-sa+p.uncertainty_ns,oa-sb+p.uncertainty_ns)>=p.distance_mm:raise ValueError('cross-wing causal bound')
            last=slot;setbit(data,j,a)
            if sym:
                x,y=divmod(sym-1,2);win=int((a^bb)==x*y)
                if tests<p.test_cap:setbit(data,p.n+tests,win)
                tests+=1;wins+=win
        if f.read(1) or s.read(1):raise ValueError('extra record/schedule')
    if not (hmac.compare_digest(rm.hexdigest(),tags[0]) and hmac.compare_digest(sm.hexdigest(),tags[1])):raise ValueError('authentication failed')
    good=wins>=p.wins and tests<=p.test_cap
    # Failed block never used for extraction. Private padded record only on good.
    if good:
        fd=os.open(out,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
        with os.fdopen(fd,'wb') as f:f.write(data);f.flush();os.fsync(f.fileno())
    return good,last

# Header: constant length across both branches, public policy, one pass bit.
HDR=struct.Struct('<4s16s32sQQB')
def header(p,sid,flag):return HDR.pack(b'QRG8',bytes.fromhex(sid),p.digest(),p.blocks,p.m,flag)
def syncdir(d):
    fd=os.open(d,os.O_RDONLY|os.O_DIRECTORY)
    try:os.fsync(fd)
    finally:os.close(fd)

def create_private(path):
    fd=os.open(path,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600)
    return os.fdopen(fd,'wb')

class ReleaseGate:
    """Trusted single-process reference; tick supplied by external trusted clock.
    Private stage on same filesystem as output. No observers of ready state,
    file metadata, staging errors, CPU/storage traffic or logs allowed.
    Exactly one release call at prescribed logical tick; no real-time/crash guarantee.
    """
    def __init__(self,p,sid,private,dest,state):
        p.check();self.p=p;self.sid=sid;self.private=Path(private).resolve();self.dest=Path(dest);self.ready=False;self.released=False
        if not re.fullmatch(r'[0-9a-f]{32}',sid) or self.private.stat().st_mode&0o077:raise ValueError('private gate directory')
        # consume one-time session before any acquisition processing
        claim(state,sid)
        self.abort=self.private/'abort.envelope';self.ok=self.private/'pass.envelope';self.bytes=HDR.size+p.blocks*((p.m+7)//8)
        with create_private(self.abort) as f:
            f.write(header(p,sid,0));remaining=self.bytes-HDR.size;zero=bytes(1<<20)
            while remaining:
                k=min(remaining,len(zero));f.write(zero[:k]);remaining-=k
            f.flush();os.fsync(f.fileno())
        syncdir(self.private)
    def arm(self,source,tick):
        if self.released or self.ready or not 0<=tick<self.p.deadline_tick:raise ValueError('late or duplicate arm')
        # All validation and fsync occur before the trusted release deadline.
        with safeopen(source) as f,create_private(self.ok) as w:
            h=f.read(HDR.size)
            if h!=header(self.p,self.sid,1):raise ValueError('pass frame header')
            w.write(h);length=(self.p.m+7)//8
            for _ in range(self.p.blocks):
                remaining=length;last=0
                while remaining:
                    b=f.read(min(remaining,1<<20))
                    if not b:raise ValueError('short pass frame')
                    last=b[-1];w.write(b);remaining-=len(b)
                if self.p.m%8 and last>>(self.p.m%8):raise ValueError('noncanonical padding')
            if f.read(1):raise ValueError('long pass frame')
            w.flush();os.fsync(w.fileno())
        syncdir(self.private);self.ready=True
    def release(self,tick):
        if self.released or tick!=self.p.deadline_tick:raise ValueError('not release tick or already released')
        self.released=True
        os.link(self.ok if self.ready else self.abort,self.dest,follow_symlinks=False)
        syncdir(self.dest.parent)
        return self.ready

def stage_session(p,key,sid,records,schedules,tags,gate,exe,seed_supplier,tick):
    """Returns a private diagnostic. Never publish this return value or exceptions.
    A trusted clock must ensure arm has actually completed before cutoff."""
    if not(len(records)==len(schedules)==len(tags)==p.blocks):raise ValueError('block count')
    with tempfile.TemporaryDirectory(prefix='private-stage-',dir=gate.private) as td:
        t=Path(td);allpass=True;last=None
        for i in range(p.blocks):
            good,last=validate_compress(p,key,sid,i,records[i],schedules[i],tags[i],t/f'raw{i}',last);allpass=allpass and good
        if not allpass:return False
        seed=seed_supplier(p.N-1)
        if type(seed) is not bytes or len(seed)!=(p.N+6)//8 or ((p.N-1)%8 and seed[-1]>>((p.N-1)%8)):raise ValueError('seed length/padding')
        sp=t/'seed'
        with create_private(sp) as f:f.write(seed)
        final=t/'staged'
        with create_private(final) as w:
            w.write(header(p,sid,1))
            for i in range(p.blocks):
                o=t/'hash';subprocess.run([str(exe),'dense',str(p.N),str(p.m),str(p.B),str(t/f'raw{i}'),str(sp),str(o)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
                with safeopen(o) as f:
                    if os.fstat(f.fileno()).st_size!=(p.m+7)//8:raise ValueError('hash size')
                    shutil.copyfileobj(f,w,1<<20)
                o.unlink();(t/f'raw{i}').unlink()
            w.flush();os.fsync(w.fileno())
        gate.arm(final,tick)
        return True
