#!/usr/bin/env python3
"""R06 deterministic tests; no private random bits. --full additionally runs a
special structured production-dimension diagnostic (5.8 GB temporary disk)."""
import hashlib,json,random,subprocess,tempfile,sys,time,platform,argparse
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent
N=20_000_000_000;M=6_263_154_593;L=1_303_552_736

def physical():
    a=F(1414213562373095,10**15);b=a+F(1,10**15);assert a*a<2<b*b
    x=F(2,5);z=F(3,50);h=F(99,100);q=(h*x)**2*(z-z**3/6)**4/2;qu=(h*x)**2*(z-z**3/6+z**5/120)**4/2
    eta=F(999,1000)**2;v=F(999,1000)*F(998,1000);st=2*a*v*eta**2;d=F(1,10**9);sh=(q*st-(1-q)*d*2*b)/(q+(1-q)*d);req=2*b*F(99,100)**2*F(98,100)+2*F(1,100)**2
    assert sh>req;assert 1666*F(3,5)<1000<=1667*F(3,5)<=2048*F(3,5);assert 299792458*F(220,10**9)<100
    nu=F(5*10**9,3);R=lambda u:nu*u/(1+1666*u);rlo=R(q);rhi=R(qu+d*(1-qu));net=8*(M-L)-(N-1)
    J=80*10**9; horizon=550*86400; attempts=int(horizon*nu); eligible=attempts-J*1666; mu=eligible*q; ex=(mu-J)**2/(2*mu);assert mu>J and ex>56
    return dict(horizon_days=550,horizon_attempts=attempts,horizon_conservative_eligible=eligible,horizon_mean_lower=float(mu),horizon_chernoff_exponent_lower=float(ex),q_lo=float(q),q_hi=float(qu),q_exact_lower=str(q),eta_lower=float(eta),visibility_lower=float(v),S_true_lower=float(st),S_flag_lower=float(sh),S_required_upper=float(req),false_flag_limit=float(q*(st-req)/((1-q)*(req+2*b))),min_slots=1667,design_slots=2048,spacing_ns=1000.2,causal_length_m=65.95434076,rate_lower=float(rlo),rate_upper=float(rhi),mean_days=[float((F(80*10**9)/rhi-F(1666)/nu)/86400),float((F(80*10**9)/rlo-F(1666)/nu)/86400)],net_bps_upper=float(F(net,80*10**9)*rhi),scope='independent honest attempts; targets not measurements')
def ledger(B):
    r=N-M;A=(r+B-1)//B;C=(N-1+B-1)//B;k0=max(0,(r-1)//B-1);k1=(N-2)//B
    return dict(B=B,pairs=sum(max(0,min(k,A-1)-max(0,k-C+1)+1) for k in range(k0,k1+1)),diagonals=k1-k0+1,workspace_arrays_bytes=12*B//8,reader_buffers_bytes=2*(B//8+17),writer_buffer_bytes=2**20)
def fix(n,tag):
    x=bytearray(hashlib.shake_256(tag.encode()).digest((n+7)//8))
    if n%8:x[-1]&=(1<<(n%8))-1
    return bytes(x)
def run(*a):return json.loads(subprocess.check_output([str(x) for x in a],text=True))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dense(t,new,old):
    rng=random.Random(61209);cases=0
    for n,m in [(2,1),(65,1),(65,64),(129,63),(129,64),(129,65),(257,7),(257,250),(1025,513)]+[(n:=rng.randrange(2,4096),rng.randrange(1,n)) for i in range(24)]:
        raw=fix(n,f'raw{n}-{m}');seed=fix(n-1,f'seed{n}-{m}');(t/'raw').write_bytes(raw);(t/'seed').write_bytes(seed)
        X=int.from_bytes(raw,'little');S=int.from_bytes(seed,'little');r=n-m;rev=int(f'{X>>m:0{r}b}'[::-1],2);mask=(1<<r)-1
        y=sum((((X>>i)&1)^((rev&((S>>i)&mask)).bit_count()&1))<<i for i in range(m)).to_bytes((m+7)//8,'little')
        for B in [64,128,512,2048]:
            o=t/'out';run(new,'dense',n,m,B,t/'raw',t/'seed',o);assert o.read_bytes()==y;o.unlink();cases+=1
    n,m=8388608,2500003;raw=fix(n,'r06-dense');seed=fix(n-1,'r06-seed');(t/'raw').write_bytes(raw);(t/'seed').write_bytes(seed)
    bench=[]
    for B in [2**20,2**19]:
        o=t/'out';q=run(new,'dense',n,m,B,t/'raw',t/'seed',o);q['sha256']=digest(o);bench.append(q);o.unlink()
    o=t/'out';ref=run(old,n,m,2**20,t/'raw',t/'seed',o);ref['sha256']=digest(o);assert all(z['sha256']==ref['sha256'] for z in bench)
    X=int.from_bytes(raw,'little');S=int.from_bytes(seed,'little');r=n-m;rev=int(f'{X>>m:0{r}b}'[::-1],2);mask=(1<<r)-1;Y=int.from_bytes(o.read_bytes(),'little')
    indices=[0,1,63,64,m-1]+[rng.randrange(m) for _ in range(20)]
    for i in indices:assert (Y>>i)&1==(((X>>i)&1)^((rev&((S>>i)&mask)).bit_count()&1))
    o.unlink();(t/'raw').write_bytes(b'\x01\x00');(t/'seed').write_bytes(b'\x01');o.write_bytes(b'keep')
    assert subprocess.run([str(new),'dense','9','2','64',str(t/'raw'),str(t/'seed'),str(o)],capture_output=True).returncode!=0 and o.read_bytes()==b'keep';o.unlink();(t/'raw').write_bytes(b'\x01\xff')
    assert subprocess.run([str(new),'dense','9','2','64',str(t/'raw'),str(t/'seed'),str(o)],capture_output=True).returncode!=0 and not o.exists()
    return dict(small_cases=cases,dense_benchmarks=bench,old_GMP_reference=ref,independent_coordinates=len(indices),no_clobber=True,invalid_padding_rejected=True)
def repeat(f,p,n):
    c=p*(2**22//len(p));q,r=divmod(n,len(c))
    for _ in range(q):f.write(c)
    f.write(c[:r])
def full(t,new):
    r=N-M;sword=bytes.fromhex('c937a61d25ef810b');yword=bytes.fromhex('a9d305f8742cae61');a=t/'raw';s=t/'seed';o=t/'out';st=time.monotonic()
    with a.open('wb') as f:
        repeat(f,yword,M//8)
        if M%8:f.write(bytes([(yword[M//8%8]&((1<<(M%8))-1))|((255<<(M%8))&255)]))
        repeat(f,b'\xff',(N+7)//8-(M+7)//8)
    with s.open('wb') as f:
        repeat(f,sword,(N-1)//8)
        if (N-1)%8:f.write(bytes([sword[(N-1)//8%8]&((1<<((N-1)%8))-1)]))
    q=run(new,'ones-fixture',N,M,2**22,a,s,o)
    ss=int.from_bytes(sword,'little');yy=int.from_bytes(yword,'little');cycles,tail=divmod(r,64);w=0
    for i in range(64):w|=(((cycles%2)*(ss.bit_count()%2)^sum((ss>>((i+j)%64))&1 for j in range(tail))%2)^((yy>>i)&1))<<i
    pattern=w.to_bytes(8,'little');chunk=pattern*(2**22//8);left=M//8;count=0;sha=hashlib.sha256()
    with o.open('rb') as f:
        while left:
            k=min(left,len(chunk));b=f.read(k);assert b==chunk[:k];sha.update(b);left-=k;count+=k
        if M%8:b=f.read(1);assert b==bytes([pattern[M//8%8]&((1<<(M%8))-1)]);sha.update(b);count+=1
        assert not f.read(1)
    q.update(raw_bytes=a.stat().st_size,seed_bytes=s.stat().st_size,output_bytes=count,sha256=sha.hexdigest(),expected_periodic_word=pattern.hex(),all_bytes_match=True,total_fixture_seconds=time.monotonic()-st,scope='Structured all-one raw suffix only; not general dense production extraction')
    return q
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');args=ap.parse_args();rep=dict(physical=physical(),full_dense_ledger=[ledger(2**i) for i in [20,22,24,26,28]],python=sys.version,platform=platform.platform())
    with tempfile.TemporaryDirectory(prefix='qrng6-') as td:
        t=Path(td);new=t/'mt6';old=t/'mt5'
        subprocess.run(['g++','-std=c++17','-O3','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(new)],check=True);subprocess.run(['g++','-std=c++17','-O3',str(P/'modified_toeplitz_r05.cpp'),'-lgmpxx','-lgmp','-o',str(old)],check=True)
        rep['tests']=dense(t,new,old);(P/'verification_r06.json').write_text(json.dumps(rep,indent=2)+'\n');print('dense PASS',flush=True)
        if args.full:rep['full_structured']=full(t,new)
    (P/'verification_r06.json').write_text(json.dumps(rep,indent=2)+'\n');print(json.dumps(rep,indent=2))
