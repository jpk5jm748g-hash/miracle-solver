#!/usr/bin/env python3
"""Scaled full-session fault and pre-seed cap regression, deterministic fixtures."""
import tempfile,subprocess,random,json,time
from pathlib import Path
from hashlib import sha256
from controller_r09 import *
from test_r09 import fixture
P=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as td:
    t=Path(td);exe=t/'mt';subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(exe)],check=True)
    p=RicePolicy(2048,1001,8,90,2048*8*1667+1,1000,B=1024,test_cap=130,deadline_tick=5,loss_cap=25,rice_r=2);p.check()
    rng=random.Random(20261214);records=[];schedules=[];raws=[];st=time.monotonic();key=sha256(b'public-test-key').digest();ledger=t/'ledger';ledger.mkdir(mode=0o700)
    for i in range(p.blocks):
        rec=t/f'rec{i}';sch=t/f'sch{i}';inds=set(rng.sample(range(p.n),120));A=bytearray((p.n+7)//8);W=bytearray()
        with rec.open('wb') as f,sch.open('wb') as s:
            for j in range(p.n):
                a=rng.randrange(2);sym=rng.randrange(1,5) if j in inds else 0;setbit(A,j,a)
                if sym:
                    win=int(len(W)%9!=0);W.append(win);x,y=divmod(sym-1,2);b=a^(x*y)^(1-win)
                else:b=rng.randrange(2)
                f.write(RECORD.pack((i*p.n+j)*1667,600,621,621,820,820,sym|(a<<3)|(b<<4)));s.write(bytes([sym]))
        records.append(rec);schedules.append(sch);raws.append(pack(bytes(A),p.n,bytes(W),p.code)[0])
    seed=fixture(p.N-1,'R09-control-seed');S=int.from_bytes(seed,'little');calls=[]
    def supplier(n):assert n==p.N-1;calls.append(n);return seed
    def prepare(k):
        sid=f'{k:032x}';private=t/f'private{k}';private.mkdir(mode=0o700);dest=t/f'public{k}';gate=ReleaseGate(p,sid,private,dest,ledger)
        tags=[(auth_file(key,sid,p,i,b'R',records[i]),auth_file(key,sid,p,i,b'S',schedules[i])) for i in range(p.blocks)]
        return sid,dest,gate,tags
    expected=b'';r=p.N-p.m;mask=(1<<r)-1
    for raw in raws:
        X=int.from_bytes(raw,'little');rev=int(f'{X>>p.m:0{r}b}'[::-1],2);Y=sum((((X>>j)&1)^((rev&((S>>j)&mask)).bit_count()&1))<<j for j in range(p.m));expected+=Y.to_bytes((p.m+7)//8,'little')
    sid,d,g,tags=prepare(1);assert stage(p,key,sid,records,schedules,tags,g,[(exe,1024),(exe,512),(Path('/bin/false'),1024)],supplier,3)
    assert not d.exists() and g.release(5) and d.read_bytes()==header(p,sid,1)+expected
    sid,d,g,tags=prepare(2);assert not stage(p,key,sid,records,schedules,tags,g,[(exe,1024),(Path('/bin/false'),512),(Path('/bin/false'),1024)],supplier,3)
    assert not g.release(5) and d.read_bytes()==header(p,sid,0)+bytes(len(expected))
    # Flip 13 successful test outcomes in final block, keeping score >=90 but loss>25.
    old=records[-1].read_bytes();z=bytearray(old);modified=0
    for j,sym in enumerate(schedules[-1].read_bytes()):
        if sym and modified<13:
            a=(z[(j+1)*RECORD.size-1]>>3)&1;b=(z[(j+1)*RECORD.size-1]>>4)&1;x,y=divmod(sym-1,2)
            if a^b==x*y:z[(j+1)*RECORD.size-1]^=16;modified+=1
    assert modified==13;records[-1].write_bytes(z)
    sid,d,g,tags=prepare(3);assert not stage(p,key,sid,records,schedules,tags,g,[(exe,1024)]*3,supplier,3);assert not g.release(5) and len(calls)==2
    records[-1].write_bytes(old)
    # Mutate after authentication; abort before seed.
    sid,d,g,tags=prepare(4);z=bytearray(old);z[-1]^=8;records[-1].write_bytes(z)
    try:stage(p,key,sid,records,schedules,tags,g,[(exe,1024)]*3,supplier,3)
    except ValueError:pass
    else:raise AssertionError('unauthenticated data accepted')
    assert not g.release(5) and len(calls)==2
    rep=dict(blocks=p.blocks,n=p.n,N=p.N,m=p.m,one_lane_fail_correct_full_session=True,two_missing_abort=True,loss_cap_fail_preseed=True,authentication_tamper_preseed=True,delayed_seed_calls=len(calls),direct_matrix_full_outputs=True,seconds=time.monotonic()-st,scope='Scaled synthetic reference controller; not physical fault bounds or genuine settings/entropy.')
    (P/'verification_controller_r09.json').write_text(json.dumps(rep,indent=2)+'\n');print(json.dumps(rep),flush=True)
