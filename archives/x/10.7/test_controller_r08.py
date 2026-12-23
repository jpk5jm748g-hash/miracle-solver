#!/usr/bin/env python3
"""32-block logical-gate integration and adversarial control fixtures.
Small synthetic records; no Bell entropy or timing certification."""
from pathlib import Path
from hashlib import shake_256,sha256
import tempfile, subprocess, json, random, os, time
from controller_r08 import *
P=Path(__file__).resolve().parent

def main(t):
    st=time.monotonic(); exe=t/'mt';subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(exe)],check=True)
    p=CompressedPolicy(10000,4979,32,380,32*10000*1667+1,5000,B=4096,test_cap=470,deadline_tick=10)
    key=b'R08 private test key NOT for use';key=sha256(key).digest();state=t/'ledger';state.mkdir(mode=0o700)
    rng=random.Random(20261213);records=[];schedules=[];expected=[]
    # Synthetic winning strategies can be nonlocal; this is only an engineering fixture.
    for i in range(p.blocks):
        rec=t/f'log{i}';sch=t/f'set{i}';indices=set(rng.sample(range(p.n),460));A=0;W=0;tests=0
        with rec.open('wb') as r,sch.open('wb') as s:
            for j in range(p.n):
                sym=rng.randrange(1,5) if j in indices else 0;a=rng.randrange(2)
                win=int(tests%23!=0) if sym else 0
                x,y=divmod(sym-1,2) if sym else (0,0);b=a^(x*y)^(1-win) if sym else rng.randrange(2)
                if sym:W|=win<<tests;tests+=1
                A|=a<<j;slot=1667*(i*p.n+j)
                r.write(RECORD.pack(slot,600,621,621,820,820,sym|(a<<3)|(b<<4)));s.write(bytes([sym]))
        records.append(rec);schedules.append(sch);expected.append(A|(W<<p.n))
    seed=bytearray(shake_256(b'R08 small public fixture common seed').digest((p.N+6)//8));seed[-1]&=(1<<((p.N-1)%8))-1 if (p.N-1)%8 else 255;seed=bytes(seed);S=int.from_bytes(seed,'little');calls=[]
    def supplier(n):assert n==p.N-1;calls.append(n);return seed
    def prepare(k):
        sid=f'{k:032x}';private=t/f'private{k}';private.mkdir(mode=0o700);dest=t/f'public{k}';gate=ReleaseGate(p,sid,private,dest,state)
        tags=[(auth_file(key,sid,p,i,b'R',records[i]),auth_file(key,sid,p,i,b'S',schedules[i])) for i in range(p.blocks)]
        return sid,dest,gate,tags
    sid,dest,g,tags=prepare(1);assert stage_session(p,key,sid,records,schedules,tags,g,exe,supplier,8);assert not dest.exists()
    try:g.release(9)
    except ValueError:pass
    else:raise AssertionError('early release')
    assert not dest.exists() and g.release(10) and len(calls)==1
    h=header(p,sid,1);R=p.N-p.m;mask=(1<<R)-1
    for X in expected:
        rev=int(f'{X>>p.m:0{R}b}'[::-1],2)
        Y=sum((((X>>j)&1)^((rev&((S>>j)&mask)).bit_count()&1))<<j for j in range(p.m))
        h+=Y.to_bytes((p.m+7)//8,'little')
    assert dest.read_bytes()==h and dest.stat().st_mode&0o777==0o600
    tests={'all_32_exact_outputs':True,'no_early_publication':True,'exact_direct_matrix_oracle':True,'delayed_seed_once':True}
    try:g.release(10)
    except ValueError:tests['duplicate_release_rejected']=True
    else:raise AssertionError('duplicate')
    # Authenticated record alteration, no seed. Public frame is the same length.
    sid,dest,g,tags=prepare(2);old=records[-1].read_bytes();z=bytearray(old);z[-1]^=8;records[-1].write_bytes(z)
    try:stage_session(p,key,sid,records,schedules,tags,g,exe,supplier,8)
    except ValueError:pass
    else:raise AssertionError('tampering')
    assert not dest.exists() and not g.release(10) and len(calls)==1 and len(dest.read_bytes())==len(h) and dest.read_bytes()[HDR.size:]==bytes(len(h)-HDR.size);tests['tamper_fixed_size_abort']=True
    records[-1].write_bytes(old)
    # Test cap failure with valid authentication, score and causality.
    z=bytearray(old);sch0=schedules[-1].read_bytes();zz=bytearray(sch0)
    for j in [i for i,s in enumerate(zz) if s==0][:11]:
        zz[j]=1;z[(j+1)*RECORD.size-1]=(z[(j+1)*RECORD.size-1]&0x18)|1|(((z[(j+1)*RECORD.size-1]>>3)&1)<<4)
    records[-1].write_bytes(z);schedules[-1].write_bytes(zz)
    sid,dest,g,tags=prepare(3);assert not stage_session(p,key,sid,records,schedules,tags,g,exe,supplier,8);assert not g.release(10) and len(calls)==1;tests['test_cap_fail_preseed']=True
    records[-1].write_bytes(old);schedules[-1].write_bytes(sch0)
    # A late arm never reopens the gate; use known pass fixture copied from session 1.
    sid,dest,g,tags=prepare(4);assert not g.release(10)
    try:g.arm(t/'public1',10)
    except ValueError:tests['late_arm_rejected']=True
    else:raise AssertionError('late arm')
    # Postseed extractor failure: still only fixed-size abort, but requires theorem's failure mass charge.
    sid,dest,g,tags=prepare(5)
    try:stage_session(p,key,sid,records,schedules,tags,g,Path('/bin/false'),supplier,8)
    except subprocess.CalledProcessError:pass
    else:raise AssertionError('extractor failure')
    assert not g.release(10) and len(calls)==2 and len(dest.read_bytes())==len(h);tests['postseed_failure_abort']=True
    try:ReleaseGate(p,sid,g.private,t/'duplicate',state)
    except FileExistsError:tests['replay_rejected']=True
    else:raise AssertionError('replay')
    assert all(tests.values());report=dict(blocks=32,rounds_per_block=p.n,raw_bits_per_block=p.N,output_bits_per_block=p.m,all_pass_fixture_output_sha256=sha256(h).hexdigest(),fixed_envelope_bytes=len(h),seconds=time.monotonic()-st,tests=tests,scope='Scaled deterministic control and extraction integration. No private entropy, physical time or failure-probability evidence.')
    (P/'verification_controller_r08.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as td:main(Path(td))
