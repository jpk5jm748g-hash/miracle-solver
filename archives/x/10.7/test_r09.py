#!/usr/bin/env python3
"""Execute finite reference tests plus a full selected dense Rice-coded block.
Public SHAKE fixtures, not actual Bell data or entropy. Output files reproducible.
"""
import argparse,hashlib,json,platform,subprocess,tempfile,time
from pathlib import Path
from itertools import product
from rice_r09 import Code,encode,decode,pack,unpack
from fault_r09 import vote,verify
P=Path(__file__).resolve().parent

def small():
    n=0;mal=0
    for t in range(9):
        for l in range(t+1):
            for r in range(4):
                code=Code(t,l,r)
                seen=set()
                for v in product((0,1),repeat=t):
                    w=bytes(v)
                    if w.count(0)>l:continue
                    e,u=encode(w,code);assert u<=code.width and decode(e,t,code)==w and e not in seen;seen.add(e)
                    for an in (0,3,8,11):
                        a=(123&((1<<an)-1)).to_bytes((an+7)//8,'little');p,_=pack(a,an,w,code);assert unpack(p,an,t,code)==(a,w)
                    n+=1
    for c,t,w in [(Code(2,1,1),3,b'111'),(Code(2,1,1),2,b'\0\0'),(Code(2,1,1),2,b'\1\2')]:
        try:encode(w,c)
        except ValueError:mal+=1
        else:raise AssertionError('accepted invalid input')
    code=Code(10,2,2);e,u=encode(b'\1'*10,code);z=bytearray(e);z[u//8]|=1<<(u%8)
    try:decode(z,10,code)
    except ValueError:mal+=1
    else:raise AssertionError('accepted noncanonical code')
    return dict(rice_words=n,pack_roundtrips=4*n,malformed_rejected=mal,vote_patterns=verify())

def fixture(n,tag):
    a=bytearray(hashlib.shake_256(tag.encode()).digest((n+7)//8));
    if n%8:a[-1]&=(1<<(n%8))-1
    return bytes(a)
def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def full(design,which):
    n=design['n'];N=design['raw_bits'];m=design['output_bits'];code=Code(design['test_cap'],design['loss_cap'],design['rice_r']);assert code.width==design['code_bits']
    from fractions import Fraction as F
    t=int(n*F(design['gamma'])); start=time.monotonic()
    A=fixture(n,f'R09-A-{n}');W=hashlib.shake_256(f'R09-W-{n}'.encode()).digest(t).translate(bytes([int(i>=38) for i in range(256)]))
    assert W.count(1)>=design.get('wins',design.get('wins_recomputed')) and W.count(0)<=code.loss_cap
    raw,used=pack(A,n,W,code);assert unpack(raw,n,t,code)==(A,W);print('PACK',json.dumps(dict(n=n,N=N,m=m,test_count=t,losses=W.count(0),used=used,width=code.width,seconds=time.monotonic()-start)),flush=True)
    with tempfile.TemporaryDirectory(prefix='qrng9-') as td:
        p=Path(td);exe=p/'mt';r=p/'raw';s=p/'seed';r.write_bytes(raw);s.write_bytes(fixture(N-1,f'R09-seed-{n}'));del raw,A,W
        subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(exe)],check=True)
        from concurrent.futures import ThreadPoolExecutor
        # Different partitions, same source kernel; not independent physical failure evidence.
        partitions=[1<<26,1<<25] if n>=4*10**8 else [1<<24,1<<23]
        def run(v):
            i,B=v;o=p/f'out{i}';d=json.loads(subprocess.check_output([str(exe),'dense',str(N),str(m),str(B),str(r),str(s),str(o)],text=True));d['sha256']=digest(o);print('LANE',json.dumps(d),flush=True);return d
        with ThreadPoolExecutor(max_workers=2) as pool:lanes=list(pool.map(run,enumerate(partitions)))
        assert lanes[0]['sha256']==lanes[1]['sha256'] and (p/'out0').read_bytes()==(p/'out1').read_bytes()
        # independent direct parity oracle: raw suffix reversed by byte table, not polynomial kernel.
        rr=N-m;X=int.from_bytes(r.read_bytes(),'little');S=int.from_bytes(s.read_bytes(),'little');Y=int.from_bytes((p/'out0').read_bytes(),'little');z=(X>>m).to_bytes((rr+7)//8,'little');tab=bytes(int(f'{i:08b}'[::-1],2) for i in range(256));rev=int.from_bytes(z.translate(tab),'big')>>(8*len(z)-rr);mask=(1<<rr)-1
        ix=sorted({0,1,7,8,m-1,m//2}|{int.from_bytes(hashlib.sha256(f'{n}:{j}'.encode()).digest()[:8],'little')%m for j in range(16)})
        for j in ix:assert ((Y>>j)&1)==(((X>>j)&1)^((rev&((S>>j)&mask)).bit_count()&1))
        assert Y.bit_length()<=m
        # Simulated one-lane failure: exact majority remains the correct full frame.
        assert vote([p/'out0',p/'out1',None],(m+7)//8)==p/'out0'
        rep=dict(which=which,n=n,N=N,m=m,tests=t,code_bits=code.width,used_code_bits=used,roundtrip=True,raw_sha256=digest(r),seed_sha256=digest(s),lanes=lanes,full_byte_equality=True,direct_coordinates=ix,one_missing_lane_vote=True,wall_seconds=time.monotonic()-start,platform=platform.platform(),compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],scope='One complete synthetic block at stated dimension, not actual Bell acquisition or independent hardware faults; deterministic fixtures reproducible, not bulk archived.')
        (P/f'verification_full_{which}_r09.json').write_text(json.dumps(rep,indent=2)+'\n');print('COMPLETE',json.dumps(rep),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--full',choices=['fixed_r08','best_grid']);a.add_argument('--small',action='store_true');x=a.parse_args()
    if x.small:
        d=small();(P/'verification_small_r09.json').write_text(json.dumps(d,indent=2)+'\n');print(d,flush=True)
    if x.full:full(json.loads((P/'design_r09.json').read_text())[x.full],x.full)
