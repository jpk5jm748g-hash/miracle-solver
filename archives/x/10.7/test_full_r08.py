#!/usr/bin/env python3
"""Dense extraction-stage tests. Deterministic SHAKE fixtures are public and
are not accepted Bell records or evidence of entropy. Every byte is regenerable."""
import argparse, concurrent.futures, hashlib, json, platform, subprocess, tempfile, time
from pathlib import Path
P=Path(__file__).resolve().parent
N=104_700_000; M=49_797_671

def fixture(n, tag):
    a=bytearray(hashlib.shake_256(tag.encode()).digest((n+7)//8))
    if n%8:a[-1]&=(1<<(n%8))-1
    return bytes(a)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run_block(t, exe, seed, i, N, M, B):
    raw=t/f'raw{i:02d}'; out=t/f'out{i:02d}'
    raw.write_bytes(fixture(N,f'QRNG-R08-dense-public-block-{N}-{i:02d}'))
    r=json.loads(subprocess.check_output([str(exe),'dense',str(N),str(M),str(B),str(raw),str(seed),str(out)],text=True))
    X=int.from_bytes(raw.read_bytes(),'little'); S=int.from_bytes(seed.read_bytes(),'little'); Y=int.from_bytes(out.read_bytes(),'little')
    R=N-M; rev=int(f'{X>>M:0{R}b}'[::-1],2); mask=(1<<R)-1
    indices=sorted({0,1,7,8,M-1,M//2,int.from_bytes(hashlib.sha256(str(i).encode()).digest()[:8],'little')%M})
    for j in indices:assert ((Y>>j)&1)==(((X>>j)&1)^((rev&((S>>j)&mask)).bit_count()&1))
    assert out.stat().st_size==(M+7)//8 and Y.bit_length()<=M
    r.update(block=i,raw_sha256=digest(raw),output_sha256=digest(out),direct_matrix_coordinates=indices,output_bytes=out.stat().st_size)
    raw.unlink(); print(json.dumps(r),flush=True)
    return r

def main(workers,count,small):
    N0,M0,B=(1_047_000,497_977,1<<18) if small else (N,M,1<<24)
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='qrng8-full-') as td:
        t=Path(td); exe=t/'mt'; seed=t/'seed'; seed.write_bytes(fixture(N0-1,f'QRNG-R08-dense-public-common-seed-{N0}'))
        subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(exe)],check=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            results=list(pool.map(lambda i:run_block(t,exe,seed,i,N0,M0,B),range(count)))
        raw=t/'checkraw'; raw.write_bytes(fixture(N0,f'QRNG-R08-dense-public-block-{N0}-00')); check=t/'checkoutput'
        r=json.loads(subprocess.check_output([str(exe),'dense',str(N0),str(M0),str(B//2),str(raw),str(seed),str(check)],text=True))
        assert check.read_bytes()==(t/'out00').read_bytes();r['sha256']=digest(check)
        h=hashlib.sha256()
        for i in range(count):
            with (t/f'out{i:02d}').open('rb') as f:
                for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
        summary=dict(blocks=count,input_bits_per_block=N0,output_bits_per_block=M0,total_output_bits=count*M0,
            common_seed_bits=N0-1,common_seed_sha256=digest(seed),workers=workers,wall_seconds=time.monotonic()-start,
            framed_output_sha256=h.hexdigest(),framing='concatenated byte-padded blocks (not packed)',alternate_partition=r,
            alternate_partition_full_equality=True,direct_coordinate_checks=sum(len(x['direct_matrix_coordinates']) for x in results),results=results,
            compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],platform=platform.platform(),
            scope='Deterministic extraction-stage fixtures only; not acquisition, actual randomness, or acceptance. Raw vectors reproducible by fixture function; hashes and logs retained in slim archive.')
        (P/('verification_small_session_r08.json' if small else 'verification_full_r08.json')).write_text(json.dumps(summary,indent=2)+'\n');print('COMPLETE',json.dumps({k:v for k,v in summary.items() if k!='results'}),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--workers',type=int,default=4);a.add_argument('--count',type=int,default=32);a.add_argument('--small',action='store_true');x=a.parse_args();assert 1<=x.count<=32 and 1<=x.workers<=4;main(x.workers,x.count,x.small)
