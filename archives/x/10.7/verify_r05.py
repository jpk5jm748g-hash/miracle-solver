#!/usr/bin/env python3
"""R05 exact arithmetic, universal hashing and local executable tests.
All inputs are deterministic public fixtures, NOT private random outputs.
"""
import hashlib,json,pathlib,platform,stat,subprocess,tempfile
from fractions import Fraction as F
P=pathlib.Path(__file__).resolve().parent
N=20_000_000_000; m=6_263_154_593; L=1_303_552_736; K=6_263_155_617; D=N-1

def bit(x,i):return (x[i//8]>>(i%8))&1
def pack(x):
    out=bytearray((len(x)+7)//8)
    for i,b in enumerate(x):out[i//8]|=b<<(i%8)
    return bytes(out)
def sample(n,tag):
    x=bytearray(hashlib.shake_256(tag.encode()).digest((n+7)//8))
    if n%8:x[-1]&=(1<<(n%8))-1
    return bytes(x)
def direct(x,s,n,k):
    r=n-k;return pack([bit(x,i)^(sum(bit(x,k+j)*bit(s,i-j+r-1) for j in range(r))%2) for i in range(k)])
def oracle(x,s,n,k,indices):
    r=n-k;rev=int(''.join(str(bit(x,k+j)) for j in range(r)),2)
    seed=int.from_bytes(s,'little');mask=(1<<r)-1
    return [bit(x,i)^((rev&((seed>>i)&mask)).bit_count()&1) for i in indices]
def ledger():
    b=2**22;r=N-m;A=(r+b-1)//b;C=(D+b-1)//b;pairs=0;reads=0
    for i in range(A):
        a=i*b;al=min(b,r-a);jlo=max(0,(r-1-a-(al+b-2)+b-1)//b);jhi=min(C-1,(r-1+m-1-a)//b)
        for j in range(jlo,jhi+1):
            bb=j*b;bl=min(b,D-bb)
            if a+bb+al+bl-2>=r-1:pairs+=1;reads+=(al+7)//8+(bl+7)//8
    cases={str(c):{'gross_bits':c*m,'settings_bits':c*L,'seed_bits':D,'net_bits':c*(m-L)-D} for c in [1,4,5,8,16,64,1024,1468]}
    assert cases['4']['net_bits']<0<cases['5']['net_bits']
    error=8*(2*F(1,2**40)+F(1,2**513))+16*F(1,2**149)
    assert error<F(1,2**35) and K-m==1024
    cross=D//13_631_488+1;assert (cross-1)*13_631_488<=D<cross*13_631_488
    return dict(N=N,m=m,K=K,L=L,D=D,blocks=cases,positive_min_blocks=5,crossover_vs_r03_blocks=cross,security_8_upper='2^-35',rare_accept_upper='2^-40',ideal_honest_all_abort_upper='8*2^-80',raw_packed_bytes=(N+7)//8,seed_packed_bytes=(D+7)//8,output_packed_bytes=(m+7)//8,packed_array_total=(N+7)//8+(D+7)//8+(m+7)//8,B=b,chunk_pairs=pairs,chunk_input_byte_sum=reads,old_logical_reads=1911425000000000,ratio=1911425000000000/reads)
def universality():
    tests=0;collisions=0
    for n in range(2,8):
        for k in range(1,n):
            for d in range(1,1<<n):
                z=sum(direct(d.to_bytes((n+7)//8,'little'),s.to_bytes((n-1+7)//8,'little'),n,k)==bytes((k+7)//8) for s in range(1<<(n-1)))
                assert z==0 if d>>k==0 else z==1<<(n-1-k)
                tests+=1;collisions+=z
    return dict(difference_cases=tests,total_collisions=collisions)
def executable(exe):
    results=[]
    with tempfile.TemporaryDirectory() as td:
        d=pathlib.Path(td)
        def run(n,k,b,tag,expected=None):
            raw=sample(n,tag+'raw');seed=sample(n-1,tag+'seed');(d/'raw').write_bytes(raw);(d/'seed').write_bytes(seed);out=d/f'out_{len(results)}'
            cmd=[str(exe),str(n),str(k),str(b),str(d/'raw'),str(d/'seed'),str(out)]
            p=subprocess.run(cmd,check=True,capture_output=True,text=True);rr=json.loads(p.stdout);got=out.read_bytes()
            assert stat.S_IMODE(out.stat().st_mode)==0o600
            if expected is not None:assert got==expected
            assert subprocess.run(cmd,capture_output=True).returncode!=0 and out.read_bytes()==got
            rr.update(sha256=hashlib.sha256(got).hexdigest(),no_clobber=True,private_mode=True);results.append(rr);return raw,seed,got
        small=0
        for n,k in [(2,1),(7,3),(13,1),(13,12),(31,17),(129,37),(257,129),(1025,257)]:
            tag=f'{n}-{k}';x=sample(n,tag+'raw');s=sample(n-1,tag+'seed');want=direct(x,s,n,k)
            for b in [1,7,16,64,1024]:run(n,k,b,tag,want);small+=1
        n=8_388_608;k=2_500_003;tag='large-fixture'
        x,s,a=run(n,k,2**20,tag);_,_,b=run(n,k,2**19,tag,a);assert a==b
        indices=sorted({0,k-1,k//2,*[(i*104729)%k for i in range(32)]})
        assert oracle(x,s,n,k,indices)==[bit(a,i) for i in indices]
        (d/'bad').write_bytes(b'\xff');(d/'smallseed').write_bytes(b'\x00');badout=d/'badout'
        assert subprocess.run([str(exe),'3','1','2',str(d/'bad'),str(d/'smallseed'),str(badout)],capture_output=True).returncode!=0 and not badout.exists()
        return dict(small_crosschecks=small,large_independent_sample_checks=len(indices),large_full_output_match=True,malformed_padding_rejected=True,small_and_large=results)
def additional_checks():
    from math import ceil
    from audit_official_r05 import audit
    err=8*(2*F(1,2**40)+F(1,2**63))+16*F(1,2**149)
    assert err<F(1,2**35) and K-m-900==124
    rate=F(16936128,10000)*F(19676814857,80_000_000_000)
    with tempfile.NamedTemporaryFile() as f:
        f.write(b'invalid archive');f.flush()
        try: audit(f.name)
        except ValueError: pass
        else: raise AssertionError('invalid official archive accepted')
    return dict(leakage={'public_preseed_metadata_bits_max':900,'remaining_entropy_reserve':124,'per_block_hash_error_bound':'2^-63','eight_block_soundness_upper':'2^-35','actual_metadata_leakage_measured':False},physical={'dark_free_model_true_herald_rate_upper':1693.6128,'net_rate_upper_bit_s':float(rate),'mean_days_lower':float(F(80_000_000_000)/F(16936128,10000)/86400),'channels_necessary_for_1Mbps':ceil(F(10**6)/rate),'scope':'model bounds, not measurements; excludes extraction time and assumes parallel isolated equivalent capacity'},official_verifier_invalid_fixture_rejected=True)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        exe=pathlib.Path(d)/'mt_r05';subprocess.run(['g++','-std=c++17','-O3',str(P/'modified_toeplitz_r05.cpp'),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
        result=dict(ledger=ledger(),universality=universality(),execution=executable(exe),compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],platform=platform.platform(),scope='local deterministic fixtures; no production entropy or hardware certification')
        result.update(additional_checks())
        print(json.dumps(result,indent=2))
