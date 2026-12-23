from pathlib import Path
from dataclasses import replace
import json,subprocess,tempfile,struct
from controller_r07 import *
P=Path(__file__).resolve().parent

def main(t):
 exe=t/'mt';subprocess.run(['g++','-O3','-std=c++17','-mpclmul','-msse4.1',str(P/'stream_toeplitz_r06.cpp'),'-o',str(exe)],check=True)
 p=Policy(33,31,2,20,200000,192,B=64);key=b'K'*32;state=t/'state';state.mkdir(mode=0o700);rec=[t/f'raw{i}' for i in range(2)];sch=[t/f'sch{i}' for i in range(2)];orig=[];R=[]
 for k in range(2):
  rr=[];ss=[];X=0
  for i in range(p.n):
   sym=1+i%4;x,y=divmod(sym-1,2);a=(i+k)%2;b=a^(x*y);rr.append(RECORD.pack(1667*(k*p.n+i),600,621,621,820,820,sym|(a<<3)|(b<<4)));ss.append(sym);X|=(a|(b<<1))<<(2*i)
  orig.append(b''.join(rr));rec[k].write_bytes(orig[-1]);sch[k].write_bytes(bytes(ss));R.append(X)
 seed=bytes([0x91,0x2a,0x5b,0x74,0x2f,0xa3,0x6b,0x0c,1]);S=int.from_bytes(seed,'little');out=t/'final';calls=[]
 def supplier(n):assert n==65;calls.append(n);return seed
 def tags(sid,policy=p):return [(auth_file(key,sid,policy,i,b'R',rec[i]),auth_file(key,sid,policy,i,b'S',sch[i])) for i in range(2)]
 def sid(k):return f'{k:032x}'
 def go(k,tag=None,policy=p):return session(policy,key,sid(k),rec,sch,tag if tag else tags(sid(k),policy),state,out,exe,supplier)
 assert go(1) and len(calls)==1;expected=HEADER.pack(b'QRG7',2,31)
 for X in R:
  Y=sum((((X>>i)&1)^(sum(((X>>(31+j))&1)*((S>>(34+i-j))&1) for j in range(35))%2))<<i for i in range(31));expected+=Y.to_bytes(4,'little')
 assert out.read_bytes()==expected and out.stat().st_mode&0o777==0o600
 tests={'exact_two_block_output':True,'private_mode':True,'delayed_seed_callback':True}
 try:go(1)
 except FileExistsError:tests['replay_rejected']=True
 else:raise AssertionError('replay')
 out.unlink()
 tg=tags(sid(2));z=bytearray(orig[1]);z[-1]^=8;rec[1].write_bytes(z)
 try:go(2,tg)
 except ValueError:tests['tamper_rejected']=not out.exists() and len(calls)==1
 else:raise AssertionError('tamper')
 rec[1].write_bytes(orig[1]);tg=tags(sid(3));
 try:go(3,tg,replace(p,wins=19))
 except ValueError:tests['policy_binding']=not out.exists() and len(calls)==1
 else:raise AssertionError('policy')
 # Legitimately signed but noncausal record fails structural validation.
 z=list(RECORD.unpack(orig[1][:RECORD.size]));z[2]=620;rec[1].write_bytes(RECORD.pack(*z)+orig[1][RECORD.size:]);
 try:go(4)
 except ValueError:tests['strict_herald_margin']=not out.exists() and len(calls)==1
 else:raise AssertionError('boundary')
 rec[1].write_bytes(orig[1]);bad=bytearray(orig[1]);
 for i in range(p.n):bad[(i+1)*RECORD.size-1]^=16
 rec[1].write_bytes(bad);assert not go(5) and not out.exists() and len(calls)==1;tests['all_pass_required']=True
 rec[1].write_bytes(orig[1]);tg=tags(sid(6));
 try:go(7,tg)
 except ValueError:tests['session_binding']=not out.exists() and len(calls)==1
 else:raise AssertionError('cross-session')
 assert all(tests.values());(P/'verification_controller_r07.json').write_text(json.dumps(tests,indent=2)+'\n');print(json.dumps(tests,indent=2))
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as td:main(Path(td))
