#!/usr/bin/env python3
"""R10: span-ten reoptimization, reflection-reduced sparse local trial, exactly recertified.
Floating LSMR is a proposal only. Use --check to skip proposal and verify saved result.
"""
import json, sys, time, platform
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from check_r5 import act,pack,dot
ROOT=Path(__file__).resolve().parent
S=10**10
J={pack((2,3)):1,pack((3,2)):-1}
old=json.loads((ROOT/'drude_r7.json').read_text())
prev=F(json.loads((ROOT/'drude_r8.json').read_text())['exact'])

def exact(data):
    X={}
    for word,c in data['coefficients'].items():
        s=tuple(map(int,word));X[pack(s)]=int(c);X[pack(s[::-1])]=-int(c)
    AX=act(X);r={s:-v for s,v in AX.items()}
    for s,v in J.items():r[s]=r.get(s,0)+data['scale']*v
    return F(dot(r,r),data['scale']**2)

def proposal():
    import numpy as np, scipy
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import lsmr
    from itertools import product
    from array import array
    # Reflection reversal of bit strings with length given by nonidentity endpoints.
    R=10; rev=[int(f'{i:0{R+1}b}'[::-1],2) for i in range(1<<(R+1))]
    def refl(k):
        x,z=k;n=(x|z).bit_length();return rev[x]>>(R+1-n),rev[z]>>(R+1-n)
    def canon(k):
        t=refl(k);return (k,1) if k<t else ((t,-1) if k>t else (k,0))
    ix={}; rr=array('i');cc=array('i');vv=array('d'); words=[]; x0=[]
    for n in range(2,R+1):
        for a,z,b in product((1,2,3),product(range(4),repeat=n-2),(1,2,3)):
            s=(a,)+z+(b,)
            if s>=s[::-1] or s.count(2)%2:continue
            word=''.join(map(str,s));j=len(words);words.append(word);x0.append(old['coefficients'].get(word,0)/old['scale'])
            dd=defaultdict(int)
            for k,v in act({pack(s):1}).items():
                c,sgn=canon(k);dd[c]+=sgn*v
            for k,v in dd.items():
                if not v:continue
                i=ix.setdefault(k,len(ix));rr.append(i);cc.append(j);vv.append(v)
        print('assembled',n,len(words),len(ix),len(vv),flush=True)
    A=coo_matrix((np.frombuffer(vv,dtype=np.float64),(np.frombuffer(rr,dtype=np.int32),np.frombuffer(cc,dtype=np.int32))),shape=(len(ix),len(words))).tocsr()
    b=np.zeros(len(ix));
    for k,v in J.items():
        c,sgn=canon(k)
        if sgn==1:b[ix[c]]=v
    x0=np.array(x0); print('initial residual',2*np.linalg.norm(A@x0-b)**2, 'expected',float(F(old['exact'])),flush=True)
    assert abs(2*np.linalg.norm(A@x0-b)**2-float(F(old['exact'])))<1e-8
    d=1/np.sqrt(np.asarray(A.power(2).sum(axis=0)).ravel()); Ap=A.multiply(d).tocsr()
    res=b-A@x0
    y=lsmr(Ap,res,atol=1e-12,btol=1e-12,maxiter=360)
    dx=d*y[0]; ad=A@dx; alpha=float(res@ad/(ad@ad)) if ad@ad else 0.0
    print("correction",y[1],y[2],"alpha",alpha,"predicted residual",2*np.linalg.norm(res-alpha*ad)**2,flush=True)
    y=(x0+alpha*dx,)+y[1:]
    data={'support':R,'basis':len(words),'rows':A.shape[0],'nnz':A.nnz,'scale':S,'coefficients':{w:int(round(float(x)*S)) for w,x in zip(words,y[0]) if round(float(x)*S)},'solver':'local column-scaled SciPy LSMR proposal','iterations':int(y[2]),'python':platform.python_version(),'scipy':scipy.__version__}
    val=exact(data);assert 0<=val
    data["improved_R8"]=val<prev
    data.update(exact=str(val),value=float(val),previous_exact=str(prev));(ROOT/'drude_r10.json').write_text(json.dumps(data,separators=(',',':'))+'\n');print('CERTIFIED',str(val),float(val),flush=True)
if __name__=='__main__':
    if '--check' in sys.argv:
        data=json.loads((ROOT/'drude_r10.json').read_text());assert exact(data)==F(data['exact']);print('PASS',data['exact'])
    else:proposal()
