#!/usr/bin/env python3
"""Canonical fixed-width Rice loss-location coding (LSB-first packed bits).
All metadata/branching remains private before seed. No constant-time claim.
"""
from itertools import product
from dataclasses import dataclass
@dataclass(frozen=True)
class Code:
    test_cap:int;loss_cap:int;r:int
    def __post_init__(self):
        if not 0<=self.loss_cap<=self.test_cap or not 0<=self.r<=16:raise ValueError('code dimensions')
    @property
    def header(self):return self.loss_cap.bit_length()
    @property
    def width(self):return self.header+(self.test_cap-self.loss_cap)//(1<<self.r)+(self.r+1)*self.loss_cap

class Writer:
    def __init__(self,n):self.a=bytearray((n+7)//8);self.n=n;self.p=0
    def put(self,v,k):
        if k<0 or v<0 or v.bit_length()>k or self.p+k>self.n:raise ValueError('bit write')
        while k:
            off=self.p%8;t=min(8-off,k);self.a[self.p//8]|=(v&((1<<t)-1))<<off
            self.p+=t;k-=t;v>>=t
    def skip(self,k):
        if k<0 or self.p+k>self.n:raise ValueError('bit skip')
        self.p+=k

class Reader:
    def __init__(self,a,n):
        if len(a)!=(n+7)//8 or (n%8 and a[-1]>>(n%8)):raise ValueError('code size/padding')
        self.a=a;self.n=n;self.p=0
    def get(self,k):
        if self.p+k>self.n:raise ValueError('truncated code')
        v=s=0
        while k:
            off=self.p%8;t=min(8-off,k);v|=((self.a[self.p//8]>>off)&((1<<t)-1))<<s
            self.p+=t;k-=t;s+=t
        return v
    def zero_rest(self):
        if self.p%8 and self.get(min(8-self.p%8,self.n-self.p)):raise ValueError('nonzero tail')
        if any(self.a[(self.p+7)//8:]):raise ValueError('nonzero tail')

def encode(w,code):
    """w is bytes of binary test wins, 0=loss; fixed width and zero padding."""
    t=len(w)
    if t>code.test_cap or any(v>1 for v in w):raise ValueError('test cap/nonbinary')
    l=w.count(0)
    if l>code.loss_cap:raise ValueError('loss cap')
    a=Writer(code.width);a.put(l,code.header);prev=-1;mask=(1<<code.r)-1
    # bytes.find scans nonloss runs in compiled code, including long gaps.
    for _ in range(l):
        i=w.find(b'\0',prev+1);g=i-prev-1
        a.skip(g>>code.r);a.put(1,1);a.put(g&mask,code.r);prev=i
    return bytes(a.a),a.p

def decode(a,t,code):
    if not 0<=t<=code.test_cap:raise ValueError('test cap')
    r=Reader(a,code.width);l=r.get(code.header)
    if l>min(t,code.loss_cap):raise ValueError('loss count')
    w=bytearray(b'\1')*t;prev=-1
    for _ in range(l):
        q=0
        while not r.get(1):
            q+=1
            if prev+1+(q<<code.r)>=t:raise ValueError('gap out of bounds')
        g=(q<<code.r)|r.get(code.r);i=prev+1+g
        if i>=t:raise ValueError('loss position')
        w[i]=0;prev=i
    r.zero_rest()
    return bytes(w)

def pack(a,n,w,code):
    """A bits followed immediately by Rice code, including nonbyte boundaries."""
    if len(a)!=(n+7)//8 or (n%8 and a[-1]>>(n%8)):raise ValueError('A bits')
    enc,used=encode(w,code);N=n+code.width
    if n%8==0:return a+enc,used
    out=bytearray((N+7)//8);out[:len(a)]=a;off=n//8;shift=n%8
    for j,v in enumerate(enc):
        out[off+j]|=(v<<shift)&255
        if off+j+1<len(out):out[off+j+1]|=v>>(8-shift)
    return bytes(out),used

def unpack(raw,n,t,code):
    R=Reader(raw,n+code.width);a=bytearray(raw[:(n+7)//8]);shift=n%8
    if shift:a[-1]&=(1<<shift)-1
    if not shift:enc=raw[n//8:]
    else:
        enc=bytearray((code.width+7)//8);o=n//8
        for j in range(len(enc)):
            enc[j]=(raw[o+j]>>shift)|((raw[o+j+1]<<(8-shift))&255 if o+j+1<len(raw) else 0)
        enc=bytes(enc)
    return bytes(a),decode(enc,t,code)
