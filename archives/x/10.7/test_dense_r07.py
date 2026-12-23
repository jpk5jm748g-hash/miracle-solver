#!/usr/bin/env python3
"""Complete R07-size deterministic dense hash, independently compare R06 kernel
and direct parity coordinates. SHAKE fixtures have no certified private entropy.
"""
import hashlib,json,subprocess,tempfile,time,sys,random,platform,concurrent.futures,argparse
from pathlib import Path
P=Path(__file__).resolve().parent

def fixture(n,tag):
 b=bytearray(hashlib.shake_256(tag.encode()).digest((n+7)//8));
 if n%8:b[-1]&=(1<<(n%8))-1
 return bytes(b)
def dig(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run(exe,n,m,B,raw,seed,out):
 x=json.loads(subprocess.check_output([str(exe),'dense',str(n),str(m),str(B),str(raw),str(seed),str(out)],text=True));x['sha256']=dig(out);return x

def main(t):
 d=json.loads((P/'design_r07.json').read_text());N=d['raw_bits'];M=d['output_bits'];t.mkdir(exist_ok=True,parents=True);exe=t/'mt7';old=t/'mt6'
 subprocess.run(['g++','-O3','-std=c++17','-mavx512f','-mavx512vl','-mvpclmulqdq','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r07.cpp'),'-o',str(exe)],check=True)
 subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(old)],check=True)
 # Same function for arbitrary inputs, no fixture-specific algorithm.
 tests=0;rng=random.Random(71212)
 for n,m in [(65,3),(128,64),(512,11),(512,400),(513,257),(4099,257),(4097,4095)]+[(n:=rng.randrange(2,8192),rng.randrange(1,n)) for _ in range(32)]:
  x=fixture(n,f'raw-{n}-{m}');s=fixture(n-1,f'seed-{n}-{m}');raw=t/'raw';seed=t/'seed';out=t/'out';raw.write_bytes(x);seed.write_bytes(s);X=int.from_bytes(x,'little');S=int.from_bytes(s,'little');r=n-m;rev=int(f'{X>>m:0{r}b}'[::-1],2);mask=(1<<r)-1;want=sum((((X>>i)&1)^((rev&((S>>i)&mask)).bit_count()&1))<<i for i in range(m)).to_bytes((m+7)//8,'little')
  for B in [64,256,512,2048]:
   run(exe,n,m,B,raw,seed,out);assert out.read_bytes()==want;out.unlink();tests+=1
 # moderately large identical-input timing for matched B and independent kernel comparison
 bench=[]
 for e in [old,exe]:
  n=8388608;m=2500003;raw.write_bytes(fixture(n,'r07-8m-raw'));seed.write_bytes(fixture(n-1,'r07-8m-seed'));bench.append(run(e,n,m,2**20,raw,seed,out));out.unlink()
 assert bench[0]['sha256']==bench[1]['sha256'];print('small + intermediate PASS',tests,bench,flush=True)
 raw.write_bytes(fixture(N,'r07-full-raw-20261212'));seed.write_bytes(fixture(N-1,'r07-full-seed-20261212'));o1=t/'new';o2=t/'old'
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  a=pool.submit(run,exe,N,M,2**25,raw,seed,o1);b=pool.submit(run,old,N,M,2**24,raw,seed,o2);print('full started',N,M,flush=True);a=a.result();print('full R07 done',a,flush=True);b=b.result();print('full R06 done',b,flush=True)
 assert a['sha256']==b['sha256'] and o1.read_bytes()==o2.read_bytes()
 # Independently compute chosen output coordinates using direct matrix parity.
 X=int.from_bytes(raw.read_bytes(),'little');S=int.from_bytes(seed.read_bytes(),'little');r=N-M;rev=int(f'{X>>M:0{r}b}'[::-1],2);mask=(1<<r)-1;Y=int.from_bytes(o1.read_bytes(),'little')
 idx=sorted(set([0,1,7,8,63,64,M-1,M-2]+[rng.randrange(M) for _ in range(64)]))
 for i in idx:assert ((Y>>i)&1)==(((X>>i)&1)^((rev&((S>>i)&mask)).bit_count()&1))
 result=dict(small_cases=tests,intermediate=bench,full=[a,b],full_byte_equality=True,direct_matrix_coordinates=len(idx),raw_sha256=dig(raw),seed_sha256=dig(seed),output_bytes=o1.stat().st_size,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],platform=platform.platform(),scope='Complete arbitrary-density deterministic fixture at revised 100M-round block size; not original R06 size nor 32 real blocks; no entropy evidence')
 (P/'verification_dense_r07.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':
 with tempfile.TemporaryDirectory(prefix='qrng7-') as td:main(Path(td))
