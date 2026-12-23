#!/usr/bin/env python3
"""Independent tuple-word validation of the rational correction, Bloch shifts,
and exact modular full-rank witnesses for local residual maps."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,hashlib,platform
from verify_r2 import act
from verify_r4 import transitions
ROOT=Path(__file__).resolve().parent

def dot(a,b):
    if len(a)>len(b):a,b=b,a
    return sum(v*b.get(k,0) for k,v in a.items())

def expand(coeff):
    out={}
    for w,c in coeff.items():
        s=tuple(map(int,w));out[s]=int(c);out[s[::-1]]=-int(c)
    return out

def local_col(s,omega,prime,ii):
    n=len(s);a=(0,)+s+(0,);out=defaultdict(int)
    for x in range(n+1):
        for q,w in [((3,3),2),((1,),2),((3,),1)]:
            if len(q)==1 and not 1<=x<=n:continue
            b=[0]*(n+2);b[x:x+len(q)]=q;t=[];phase=0
            for u,v in zip(b,a):
                if not u or not v:t.append(u or v)
                elif u==v:t.append(0)
                else:t.append(6-u-v);phase+=1 if (u,v) in ((1,2),(2,3),(3,1)) else -1
            if phase%2:out[tuple(t)]+=(-1 if phase%4==1 else 1)*w
    out[a]-=ii*omega
    return {k:v%prime for k,v in out.items() if v%prime}

def rank(n,omega):
    p=1009;ii=next(i for i in range(p) if (i*i+1)%p==0);basis={};count=0
    for s in product(range(4),repeat=n):
        if not any(s):continue
        c=local_col(s,omega,p,ii)
        while c:
            k=min(c);v=c[k]
            if k not in basis:
                z=pow(v,-1,p);basis[k]={q:w*z%p for q,w in c.items()};count+=1;break
            for q,w in basis[k].items():
                val=(c.get(q,0)-v*w)%p
                if val:c[q]=val
                else:c.pop(q,None)
    assert count==4**n-1
    return count

def main():
    v=json.loads((ROOT/'drude_r7.json').read_text());w=json.loads((ROOT/'drude_r8.json').read_text());S=v['scale'];assert S==w['scale'];assert w['base_sha256']==hashlib.sha256((ROOT/'drude_r7.json').read_bytes()).hexdigest()
    X=expand(v['coefficients']);D=expand(w['corrections']);AD=act(D);A2D=act(AD);J={(2,3):1,(3,2):-1}
    q=F(v['exact'])+F(dot(AD,AD)-2*S*dot(J,AD)-2*dot(X,A2D),S*S)
    assert q==F(w['exact'])<F(v['exact'])
    print('independent residual',str(q),flush=True)
    words=0;shifts=0
    for n in range(1,8):
        for s in product(range(4),repeat=n):
            if not s[0] or not s[-1]:continue
            actual=defaultdict(int)
            for t,shift,c in transitions(s):
                if shift:actual[t,shift]+=c
            actual={k:v for k,v in actual.items() if v}
            expected={}
            if s[0] in (1,2):expected[((3,3-s[0])+s[1:],-1)]=-2 if s[0]==1 else 2
            if n>=2 and s[0]==3 and s[1] in (1,2):expected[((3-s[1],)+s[2:],1)]=-2 if s[1]==1 else 2
            assert actual==expected,(s,actual,expected)
            words+=1;shifts+=len(actual)
    print('Bloch shifts',words,shifts,flush=True)
    ranks=[]
    for n in range(1,5):
        for omega in (0,1,2,5):
            ranks.append({'n':n,'omega':omega,'rank_mod_1009':rank(n,omega),'columns':4**n-1})
    print('modular rank checks',len(ranks),flush=True)
    out={'status':'PASS','independent_drude_exact':str(q),'delta_terms':len(D),'delta_action_terms':len(AD),'delta_second_action_terms':len(A2D),'bloch_words':words,'nonzero_anchor_transitions':shifts,'local_rank_checks':ranks,'python':platform.python_version(),'external_solver':'none','note':'Rank checks are finite examples; the peeling theorem covers all real frequencies and supports.'}
    (ROOT/'verification_r8.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
