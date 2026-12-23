from pathlib import Path
import hashlib,json,subprocess,tempfile
from fractions import Fraction
from verify_r03 import schedule
P=Path(__file__).resolve().parent
D=json.loads((P/'design_r07.json').read_text())
def main(t):
 exe=t/'schedule';subprocess.run(['g++','-O3','-std=c++17',str(P/'scheduler_r07.cpp'),'-o',str(exe)],check=True)
 L=D['settings_seed_bits'];n=D['rounds_per_block'];seed=t/'seed';out=t/'out';x=bytearray(hashlib.shake_256(b'R07 scheduler public test fixture').digest((L+7)//8));x[-1]&=(1<<(L%8))-1 if L%8 else 255;seed.write_bytes(x)
 p=subprocess.run([str(exe),str(n),str(L),str(seed),str(out)],check=True,capture_output=True,text=True);r=json.loads(p.stdout);assert sum(r['counts'])==n and r['consumed']<=L and out.stat().st_size==n
 prefix=100000;seq=bytes(j for j,_ in schedule(((x[i//8]>>(i%8))&1 for i in range(L)),prefix,Fraction(93,2000),192));
 with out.open('rb') as f:assert f.read(prefix)==seq;f.seek(0);r['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
 r['independent_prefix']=prefix;r['fixture']='deterministic SHAKE-256; no entropy claim';r['budget']=L
 # Test fail-closed on exhaustion and output no-clobber.
 seed2=t/'seed2';seed2.write_bytes(bytes(24));o=t/'fail';bad=subprocess.run([str(exe),'1000','192',str(seed2),str(o)],capture_output=True);assert bad.returncode and not o.exists()
 bad=subprocess.run([str(exe),'1000',str(L),str(seed),str(out)],capture_output=True);assert bad.returncode and out.stat().st_size==n
 r.update(exhaustion_rejected=True,no_clobber=True);(P/'verification_scheduler_r07.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':
 with tempfile.TemporaryDirectory(prefix='qrng7-sched-') as x:main(Path(x))
