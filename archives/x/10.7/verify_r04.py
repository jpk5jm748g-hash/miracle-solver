#!/usr/bin/env python3
"""Exact local R04 checks, synthetic fixtures and public-mirror reanalysis.
No output in this program is claimed to be private randomness.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial, comb
import hashlib, json, subprocess, tempfile, time, sys, platform, csv
import verify_r03 as r3
BASE=Path(__file__).resolve().parent
N=10**10; M=6263154593; NET=4945970369

def pack(x):return bytes(sum(x[j+k]<<k for k in range(min(8,len(x)-j))) for j in range(0,len(x),8))
def sin_bounds(z):
    assert 0<=z<=F(1,10)
    return z-z**3/6+z**5/120-z**7/5040,z-z**3/6+z**5/120

def cos_bounds(z):
    assert 0<=z<=F(1,10)
    return 1-z*z/2+z**4/24-z**6/720,1-z*z/2+z**4/24

def derivative(x,alpha,rate=False,c=F(0),e0=F(1)):
    s,t=sin_bounds(alpha*(1-x));u,v=cos_bounds(alpha*(1-x))
    base=2/x+(1/(1-x) if rate else c/(e0+c*(1-x)))
    return base-4*alpha*v/s,base-4*alpha*u/t

def root(alpha,rate=False,c=F(0),e0=F(1)):
    a=F(1,4);b=F(1,2)
    assert derivative(a,alpha,rate,c,e0)[0]>0 and derivative(b,alpha,rate,c,e0)[1]<0
    for _ in range(32):
        mid=(a+b)/2;l,h=derivative(mid,alpha,rate,c,e0)
        if l>0:a=mid
        elif h<0:b=mid
        else:break
    return a,b

def physical():
    alpha=F(1,10);h=F(99,100);eta=F(199,200);v=F(99,100);x=F(2,5)
    sl=F(1414213562373095,10**15);su=sl+F(1,10**15)
    assert sl*sl<2<su*su
    old=lambda s:2*s*F(99,100)**2*F(98,100)+2*F(1,100)**2
    true=lambda s:2*s*eta**2*v+2*(1-eta)**2
    lower,upper=sin_bounds(alpha*(1-x));ql=(h*x*lower**2)**2/2;qu=(h*x*upper**2)**2/2
    dark_cap=ql*(true(sl)-old(su))/((1-ql)*(old(su)+2*su));assert dark_cap>0
    d=F(1,10**9);assert d<=dark_cap
    frac=ql/(ql+(1-ql)*d);s_lower=frac*true(sl)-(1-frac)*2*su;assert s_lower>=old(su)
    qroot=root(alpha);rroot=root(alpha,True);eroot=root(alpha,c=F(1),e0=F(1))
    assert F(1,3)<qroot[0]<=qroot[1]<F(334,1000)
    assert F(2,5)<rroot[0]<=rroot[1]<F(401,1000)
    assert qroot[1]<eroot[0]<eroot[1]<rroot[0]
    # rate proxy max and uniform rigorous upper bound over all x.
    nu0=10**9
    rate_upper=nu0*h*h*alpha**4*F(2,5)**2*F(3,5)**3/2
    rate_lower=nu0*ql/(1-x)
    assert rate_lower<=rate_upper
    # Dark-free model; accepted rate in [lo,hi] at the rate-optimum or upper bound.
    return dict(alpha=str(alpha),central_link_factor=str(h),downstream_eta=str(eta),true_visibility=str(v),x=str(x),q_true_interval=[float(ql),float(qu)],false_flag_probability=str(d),rigorous_dark_cap_lower=float(dark_cap),true_fraction_lower=float(frac),S_h_lower=float(s_lower),inherited_honest_S_upper=float(old(su)),q_opt_interval=list(map(float,qroot)),rate_opt_interval=list(map(float,rroot)),energy_opt_interval_e0_eq_idle=list(map(float,eroot)),illustrative_nu0=nu0,true_herald_rate_at_x_0p4_lower=float(rate_lower),max_true_rate_upper=float(rate_upper),minimum_dark_free_block_days=float(F(N,86400)/rate_upper),net_bits_per_sec_upper_dark_free=float(F(NET,N)*rate_upper),scope='model parameters, not laboratory measurements; rate bound excludes false flags and caps')

def raw_audit(path):
    data=Path(path).read_bytes();blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    # Expected Git blob identity of public mirror, not identity with primary 4TU zip.
    if blob!='6dc3c74459d9186012ecb461c12b805acc3e88c7':raise ValueError('mirror bytes differ from audited blob')
    rows=list(csv.reader(data.decode('utf-8').splitlines()));counts=[[0]*4 for _ in range(4)];seq=[];timestamps=[]
    for p in rows:
        if len(p)!=17:raise ValueError('invalid field count')
        day,run,t1,c1,t2,c2,x,y,_,__,aT,bT,ea,eb,ia,ib=map(int,p[1:]);start=lambda c:5426350 if c==0 else 5425700
        if not(c1 in (0,1) and c2 in (0,1) and c1!=c2 and start(c1)<=t1<start(c1)+52450 and start(c2)+250000<=t2<start(c2)+302450 and (ia==0 or ia>250) and (ib==0 or ib>250) and ea==eb==0):continue
        a=int(10620<aT<=14320);b=int(10620<bT<=14320);counts[2*x+y][2*(1-a)+(1-b)]+=1;seq.append(int((a^b)==x*y));timestamps.append(p[0])
    assert len(rows)==4746 and len(seq)==245 and sum(seq)==196 and counts==[[23,3,4,23],[33,11,5,30],[22,10,6,24],[4,20,21,6]] and all(x<y for x,y in zip(timestamps,timestamps[1:]))
    mean=F(sum(seq),len(seq));acf=sum((a-mean)*(b-mean) for a,b in zip(seq,seq[1:]))/sum((a-mean)**2 for a in seq)
    return dict(blob_sha=blob,total=len(rows),accepted=len(seq),wins=sum(seq),counts=counts,ordered=True,acf_exact=str(acf),acf=float(acf),seq=''.join(map(str,seq)))

def extract_checks(exe):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);raw=r3.bits_fixture(4099,b'raw-r04');seed=r3.bits_fixture(len(r3.groups(257,512))*512**2,b'seed-r04');(p/'raw').write_bytes(pack(raw));(p/'seed').write_bytes(pack(seed));expect=pack(tuple(r3.extract(raw,seed,257)));results=[]
        def run(bits,m,batch):
            t=time.perf_counter();subprocess.run([str(exe),'extract',str(p/'raw'),str(p/'seed'),str(p/'out'),str(bits),str(m),str(batch)],check=True);return time.perf_counter()-t,(p/'out').read_bytes()
        for B in (1,17,64,257):
            sec,a=run(len(raw),257,B);assert a==expect;results.append(dict(batch=B,seconds=sec))
        n=8192*192;m=8192;(p/'raw').write_bytes(hashlib.shake_256(b'r04-large-raw').digest(n//8));(p/'seed').write_bytes(hashlib.shake_256(b'r04-large-seed').digest(len(r3.groups(m,512))*32768))
        sec,a=run(n,m,8192);sec2,b=run(n,m,2048);assert a==b
        return dict(small_bits=257,small_raw_bits=4099,python_exact_sha256=hashlib.sha256(expect).hexdigest(),batch_checks=results,large_raw_bits=n,large_output_bits=m,large_batch_a_seconds=sec,large_batch_b_seconds=sec2,large_batch_match=True,large_output_sha256=hashlib.sha256(a).hexdigest())

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='raw':print(json.dumps(raw_audit(sys.argv[2]),indent=2));sys.exit()
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'fast_field_r04';subprocess.run(['g++','-std=c++17','-O3','-mpclmul','-msse2',str(BASE/'fast_field_r04.cpp'),'-o',str(exe)],check=True)
        report={'physical':physical(),'extraction':extract_checks(exe),'compiler':subprocess.check_output(['g++','--version'],text=True).splitlines()[0],'platform':platform.platform(),'scope':'local exact tests only, no production run or measured hardware'}
        print(json.dumps(report,indent=2))
