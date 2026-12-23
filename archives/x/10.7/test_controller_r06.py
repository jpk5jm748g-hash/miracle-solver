#!/usr/bin/env python3
"""Run deterministic controller integration/fault tests. No entropy claim."""
from pathlib import Path
import tempfile,subprocess,struct,json,sys
from controller_r06 import session
P=Path(__file__).resolve().parent

def main():
    n,m,b=33,31,2;c=dict(n=n,m=m,j=20,blocks=b,B=64,gate_ns=1000,distance_mm=100000,uncertainty_ns=20)
    with tempfile.TemporaryDirectory() as td:
        t=Path(td);exe=t/'mt';subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',P/'stream_toeplitz_r06.cpp','-o',exe],check=True)
        rec=[t/f'{i}.csv' for i in range(b)];sch=[t/f'{i}.txt' for i in range(b)];seed=t/'seed';seed.write_bytes(bytes([0x91,0x2a,0x5b,0x74,0x2f,0xa3,0x6b,0x0c,1]));out=t/'final';orig=[];raw=[]
        for k in range(b):
            rr=[];ss=[];X=0
            for i in range(n):
                sym=1+i%4;x,y=divmod(sym-1,2);a=(i+k)%2;bb=a^(x*y);h=1000*(k*n+i);rr.append(f'{i},{sym},{a},{bb},{h},{h+30},{h+30},{h+200},{h+200}\n');ss.append(f'{sym}\n');X|=(a|(bb<<1))<<(2*i)
            orig.append(''.join(rr));rec[k].write_text(orig[-1]);sch[k].write_text(''.join(ss));raw.append(X)
        assert session(c,rec,sch,seed,out,exe)
        S=int.from_bytes(seed.read_bytes(),'little');want=struct.pack('<4sQQ',b'QRG6',b,m)
        for X in raw:
            Y=sum(( ((X>>i)&1) ^ (sum(((X>>(m+j))&1)*((S>>(2*n-m-1+i-j))&1) for j in range(2*n-m))%2))<<i for i in range(m));want+=Y.to_bytes((m+7)//8,'little')
        assert out.read_bytes()==want
        tests={'all_pass_exact':True,'output_mode_0600':out.stat().st_mode&0o777==0o600}
        try:session(c,rec,sch,seed,out,exe)
        except FileExistsError:tests['no_clobber']=out.read_bytes()==want
        else:raise AssertionError('overwritten')
        out.unlink();rec[1].write_text(''.join(','.join([*line.split(',')[:3],str(1-int(line.split(',')[3])),*line.split(',')[4:]]) for line in orig[1].splitlines(keepends=True)))
        assert session(c,rec,sch,seed,out,exe)==False and not out.exists();tests['second_block_score_abort']=True
        faults=[('missing',orig[1].splitlines(keepends=True)[:-1]),('duplicate',orig[1].splitlines(keepends=True)+[orig[1].splitlines(keepends=True)[0]])]
        lines=orig[1].splitlines(keepends=True);z=lines[0].split(',');z[1]='0';faults.append(('wrong_setting',[','.join(z)]+lines[1:]))
        z=lines[0].split(',');z[8]=str(int(z[7])+1000)+'\n';faults.append(('causal_violation',[','.join(z)]+lines[1:]))
        for name,rr in faults:
            rec[1].write_text(''.join(rr))
            try:session(c,rec,sch,seed,out,exe)
            except ValueError:assert not out.exists();tests[name]=True
            else:raise AssertionError(name)
        rec[1].write_text(orig[1]);seed.write_bytes(b'bad')
        try:session(c,rec,sch,seed,out,exe)
        except subprocess.CalledProcessError:assert not out.exists();tests['extractor_failure_no_output']=True
        else:raise AssertionError('bad seed')
        assert all(tests.values());print(json.dumps(tests,indent=2));(P/'verification_controller_r06.json').write_text(json.dumps(tests,indent=2)+'\n')
if __name__=='__main__':main()
