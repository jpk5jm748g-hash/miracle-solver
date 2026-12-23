#!/usr/bin/env python3
"""Private reference controller, not a laboratory-certified RNG.
Trusted config, schedules, immutable acquisition records, seed and directories
are required. This does not authenticate devices, prove seed entropy, enforce
wall-clock deadlines, prevent physical leakage, or securely erase files.
Final file: QRG6 magic + uint64 b,m (little endian) + b packed m-bit blocks.
Only m bits per block are entropy-bearing; public header and pad bits are not.
"""
from pathlib import Path
import argparse,json,os,struct,subprocess,tempfile,stat,shutil

def open_regular(p):
    fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
    if not stat.S_ISREG(os.fstat(fd).st_mode):os.close(fd);raise ValueError('not a regular file')
    return os.fdopen(fd,'rb')

def validate(c,record,schedule,raw,previous):
    wins=0;pend=0;used=0;n=c['n'];last=previous
    with open_regular(record) as f,open_regular(schedule) as g,raw.open('xb') as out:
        for i in range(n):
            line=f.readline(256);s=g.readline(8)
            if not line.endswith(b'\n') or s not in (b'0\n',b'1\n',b'2\n',b'3\n',b'4\n'):raise ValueError('missing/overlong/invalid record')
            try:
                z=line[:-1].split(b',');v=[int(p) for p in z]
                if any(str(q).encode()!=p for q,p in zip(v,z)):raise ValueError('noncanonical integer')
                rid,sym,a,b,h,sa,sb,oa,ob=v
            except (ValueError,TypeError):raise ValueError('invalid record syntax') from None
            if rid!=i or sym!=int(s) or a not in (0,1) or b not in (0,1):raise ValueError('record ID/setting/output')
            if h<0 or h+c['uncertainty_ns']>min(sa,sb) or sa>oa or sb>ob:raise ValueError('herald or local timing')
            if last is not None and h-last<c['gate_ns']:raise ValueError('overlapping admitted rounds')
            if 300*max(0,ob-sa+c['uncertainty_ns'],oa-sb+c['uncertainty_ns'])>=c['distance_mm']:raise ValueError('cross-wing causal bound')
            last=h
            if sym:
                x,y=divmod(sym-1,2);wins+=int((a^b)==x*y)
            pend|=(a|(b<<1))<<used;used+=2
            if used==8:out.write(bytes([pend]));pend=used=0
        if f.read(1) or g.read(1):raise ValueError('extra trials')
        if used:out.write(bytes([pend]))
        out.flush();os.fsync(out.fileno())
    return wins>=c['j'],last

def session(c,records,schedules,seed,dest,exe):
    # Seed file is supplied by a trusted operator AFTER all acquisition. No seed
    # generation is claimed. The controller cannot prove that ordering itself.
    keys=('n','m','j','blocks','B','gate_ns','distance_mm','uncertainty_ns')
    if any(type(c.get(k)) is not int for k in keys):raise ValueError('bad config')
    n,m,j,b=c['n'],c['m'],c['j'],c['blocks']
    if not (0<n and 0<m<2*n and 0<=j<=n and b>0 and c['gate_ns']>0 and c['distance_mm']>0 and c['uncertainty_ns']>=0):raise ValueError('bad config')
    if not (len(records)==len(schedules)==b):raise ValueError('block count')
    dest=Path(dest);parent=dest.parent.resolve();dest=parent/dest.name
    with tempfile.TemporaryDirectory(prefix='.qrng-session-',dir=parent) as td:
        t=Path(td);passed=True;last=None
        for i in range(b):
            ok,last=validate(c,records[i],schedules[i],t/f'raw{i}',last);passed=passed and ok
        if not passed:return False
        # No output before the all-pass decision; every file below stays private.
        for i in range(b):subprocess.run([str(exe),'dense',str(2*n),str(m),str(c['B']),str(t/f'raw{i}'),str(seed),str(t/f'hash{i}')],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
        final=t/'session.bin';fd=os.open(final,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
        with os.fdopen(fd,'wb') as f:
            f.write(struct.pack('<4sQQ',b'QRG6',b,m))
            for i in range(b):
                p=t/f'hash{i}'
                if p.stat().st_size!=(m+7)//8:raise ValueError('wrong extractor length')
                with open_regular(p) as q:shutil.copyfileobj(q,f,1<<20)
            f.flush();os.fsync(f.fileno())
        # Same-filesystem hard link; atomic visibility, no replacement. On crash
        # before directory fsync, durability is not promised. No secure erasure.
        os.link(final,dest,follow_symlinks=False)
        d=os.open(parent,os.O_DIRECTORY|os.O_RDONLY)
        try:os.fsync(d)
        finally:os.close(d)
        return True

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('config');p.add_argument('record_dir');p.add_argument('schedule_dir');p.add_argument('seed');p.add_argument('destination');p.add_argument('extractor');a=p.parse_args();c=json.loads(Path(a.config).read_text());b=c['blocks']
    print('PASS' if session(c,[Path(a.record_dir)/f'{i}.csv' for i in range(b)],[Path(a.schedule_dir)/f'{i}.txt' for i in range(b)],Path(a.seed),Path(a.destination),Path(a.extractor).resolve()) else 'ABORT')
