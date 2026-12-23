#!/usr/bin/env python3
"""Engineering reference: fixed policy, compact records and authenticated log snapshots.
HMAC integrity is computational, not part of information-theoretic DI proof.
Trusted private directories, acquisition logger, scheduler, and seed source are essential.
The seed supplier is called only after every authenticated block passes. The caller must
supply true independent uniform bits; this software cannot demonstrate their entropy.
No fixed-time public release, crash-complete recovery or secure erasure is claimed.
"""
from pathlib import Path
from dataclasses import dataclass,asdict
from hashlib import sha256
import hmac,struct,json,os,tempfile,stat,subprocess,shutil,re
RECORD=struct.Struct('<QHHHHHB') # attempt slot, herald, sa,sb,oa,ob, packed sym/a/b
HEADER=struct.Struct('<4sQQ')
@dataclass(frozen=True)
class Policy:
    n:int; m:int; blocks:int; wins:int; horizon_slots:int; settings_bits:int
    gate_slots:int=1667; distance_mm:int=100000; uncertainty_ns:int=20
    herald_max:int=600; settings_min:int=621; output_max:int=820; B:int=1<<24
    def check(self):
        if not all(type(v) is int for v in asdict(self).values()):raise ValueError('noninteger policy')
        if not (0<self.m<2*self.n and 0<self.wins<=self.n and self.blocks>0 and self.horizon_slots>0 and self.settings_bits>=192 and self.gate_slots>0 and self.uncertainty_ns>=0 and self.distance_mm>0 and 0<self.herald_max<self.settings_min<=self.output_max<=65535 and self.B>=64 and not(self.B&(self.B-1))):raise ValueError('invalid policy')
    def digest(self):self.check();return sha256(json.dumps(asdict(self),sort_keys=True,separators=(',',':')).encode()).digest()
def production_policy():
    return Policy(100_000_000,49_797_671,32,3_933_274,23*86400*5*10**9//3,36_751_983)
def safeopen(p):
    fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
    if not stat.S_ISREG(os.fstat(fd).st_mode):os.close(fd);raise ValueError('not regular')
    return os.fdopen(fd,'rb')
def mac_init(key,sid,p,i,kind):
    if len(key)<32 or not re.fullmatch(r'[0-9a-f]{32}',sid) or kind not in (b'R',b'S'):raise ValueError('key/session/domain')
    return hmac.new(key,b'QRNG-R07\0'+bytes.fromhex(sid)+p.digest()+struct.pack('<Q',i)+kind,'sha256')
def auth_file(key,sid,p,i,kind,path):
    mac=mac_init(key,sid,p,i,kind)
    with safeopen(path) as f:
        for chunk in iter(lambda:f.read(1<<20),b''):mac.update(chunk)
    return mac.hexdigest()
def validated_block(p,key,sid,i,record,schedule,tags,out,last):
    # Authenticate the same bytes that are actually parsed, not a later reopened source.
    rm=mac_init(key,sid,p,i,b'R');sm=mac_init(key,sid,p,i,b'S');wins=0;pending=0;used=0
    with safeopen(record) as f,safeopen(schedule) as s,out.open('xb') as w:
        for _ in range(p.n):
            b=f.read(RECORD.size);z=s.read(1)
            if len(b)!=RECORD.size or len(z)!=1:raise ValueError('missing record/schedule')
            rm.update(b);sm.update(z);slot,h,sa,sb,oa,ob,v=RECORD.unpack(b);sym=v&7;a=(v>>3)&1;bb=(v>>4)&1
            if v>>5 or sym>4 or z[0]!=sym:raise ValueError('reserved/setting')
            if not (slot<p.horizon_slots and (last is None or slot-last>=p.gate_slots)):raise ValueError('slot order/horizon')
            if not (h<=p.herald_max and p.settings_min<=min(sa,sb) and h+p.uncertainty_ns<min(sa,sb) and sa<=oa<=p.output_max and sb<=ob<=p.output_max):raise ValueError('herald/local deadline')
            if 300*max(0,ob-sa+p.uncertainty_ns,oa-sb+p.uncertainty_ns)>=p.distance_mm:raise ValueError('cross-wing causal bound')
            last=slot
            if sym:
                x,y=divmod(sym-1,2);wins+=int((a^bb)==x*y)
            pending|=(a|(bb<<1))<<used;used+=2
            if used==8:w.write(bytes([pending]));pending=used=0
        if f.read(1) or s.read(1):raise ValueError('extra record/schedule')
        if used:w.write(bytes([pending]))
        if not (hmac.compare_digest(rm.hexdigest(),tags[0]) and hmac.compare_digest(sm.hexdigest(),tags[1])):raise ValueError('authentication failed')
        w.flush();os.fsync(w.fileno())
    return wins>=p.wins,last

def claim(state,sid):
    if not re.fullmatch(r'[0-9a-f]{32}',sid):raise ValueError('session id')
    f=os.open(Path(state)/sid,os.O_CREAT|os.O_EXCL|os.O_WRONLY|os.O_NOFOLLOW,0o600)
    try:os.write(f,b'consumed\n');os.fsync(f)
    finally:os.close(f)
    d=os.open(state,os.O_DIRECTORY|os.O_RDONLY)
    try:os.fsync(d)
    finally:os.close(d)

def session(p,key,sid,records,schedules,tags,state,dest,exe,seed_supplier):
    p.check();dest=Path(dest);parent=dest.parent.resolve();dest=parent/dest.name
    if not(len(records)==len(schedules)==len(tags)==p.blocks):raise ValueError('block count')
    # Private ledger consumes a session even on abort; no retry with the same id.
    claim(state,sid)
    with tempfile.TemporaryDirectory(prefix='.qrng-r07-',dir=parent) as td:
        t=Path(td);ok=True;last=None
        for i in range(p.blocks):
            good,last=validated_block(p,key,sid,i,records[i],schedules[i],tags[i],t/f'raw{i}',last);ok=ok and good
        if not ok:return False
        seed=seed_supplier(2*p.n-1) # after all accepted records locked/validated
        if type(seed) is not bytes or len(seed)!=(2*p.n+6)//8 or ((2*p.n-1)%8 and seed[-1]>>((2*p.n-1)%8)):raise ValueError('seed length/padding')
        sp=t/'seed';sp.write_bytes(seed)
        final=t/'session.bin';fd=os.open(final,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
        with os.fdopen(fd,'wb') as w:
            w.write(HEADER.pack(b'QRG7',p.blocks,p.m))
            for i in range(p.blocks):
                o=t/'hash';subprocess.run([str(exe),'dense',str(2*p.n),str(p.m),str(p.B),str(t/f'raw{i}'),str(sp),str(o)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
                with safeopen(o) as f:
                    if os.fstat(f.fileno()).st_size!=(p.m+7)//8:raise ValueError('hash size')
                    if p.m%8:
                        f.seek(-1,2)
                        if f.read(1)[0]>>(p.m%8):raise ValueError('hash padding')
                        f.seek(0)
                    shutil.copyfileobj(f,w,1<<20)
                o.unlink();(t/f'raw{i}').unlink()
            w.flush();os.fsync(w.fileno())
        os.link(final,dest,follow_symlinks=False);d=os.open(parent,os.O_DIRECTORY|os.O_RDONLY)
        try:os.fsync(d)
        finally:os.close(d)
        return True
