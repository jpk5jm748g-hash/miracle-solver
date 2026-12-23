#!/usr/bin/env python3
"""Exact rational coordinate augmentation; R7 residual is a retained certificate."""
import json, hashlib, platform
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from check_r5 import act,pack,dot
ROOT=Path(__file__).resolve().parent

def word(k):
    x,z=k
    return tuple((0,1,3,2)[((x>>i)&1)+2*((z>>i)&1)] for i in range((x|z).bit_length()))

def pair(k):
    s=word(k); t=s[::-1]
    if s==t or s.count(2)%2:return None
    return pack(min(s,t)),pack(max(s,t))

def run():
    v=json.loads((ROOT/'drude_r7.json').read_text());X={}
    for s,c in v['coefficients'].items():
        t=tuple(map(int,s));X[pack(t)]=c;X[pack(t[::-1])]=-c
    S=v['scale'];J={pack((2,3)):1,pack((3,2)):-1};base=F(v['exact']);cur=int(base*S*S)
    assert F(cur,S*S)==base
    seeds=sorted(v['coefficients'],key=lambda s:(-abs(v['coefficients'][s]),s))
    cand=set()
    for s in seeds[:25]+[s for s in seeds if len(s)==10][:12]:
        k=pack(tuple(map(int,s)));p=pair(k)
        if p:cand.add(p)
        for k2 in act(act({k:1})):
            if (k2[0]|k2[1]).bit_length()>11:continue
            p=pair(k2)
            if p:cand.add(p)
    # Select a deterministic subset of 400, prioritizing new support, plus seed pairs.
    ranked=sorted(cand,key=lambda p:(-len(word(p[0])),word(p[0])))
    sel=set(ranked[:320])|{pair(pack(tuple(map(int,s)))) for s in seeds[:80]};sel.discard(None)
    cols=[]
    for k,t in sorted(sel):
        a=act({k:1,t:-1});den=dot(a,a)
        if den:
            a2=act(a);g=S*dot(J,a)+dot(X,a2)
            cols.append((F(g*g,den),k,t,a,a2,den))
    cols.sort(key=lambda c:(-c[0],c[1]));corr=defaultdict(int);hist=[]
    print('candidates',len(cand),'used',len(cols),flush=True)
    for sweep in range(4):
        changes=0
        for _,k,t,a,a2,den in cols:
            g=S*dot(J,a)+dot(X,a2);q=round(F(g,den))
            decrease=2*q*g-q*q*den
            assert decrease>=0
            if not decrease:continue
            X[k]=X.get(k,0)+q;X[t]=X.get(t,0)-q;corr[k]+=q;cur-=decrease;changes+=1
        hist.append({'sweep':sweep+1,'updates':changes,'upper_exact':str(F(cur,S*S)),'upper':float(F(cur,S*S))})
        print(hist[-1],flush=True)
    assert cur<int(base*S*S)
    result={'status':'PASS','base_sha256':hashlib.sha256((ROOT/'drude_r7.json').read_bytes()).hexdigest(),'scale':S,'candidate_count':len(cand),'retained':len(cols),'corrections':{''.join(map(str,word(k))):c for k,c in sorted(corr.items()) if c},'history':hist,'exact':str(F(cur,S*S)),'upper':float(F(cur,S*S)),'previous':v['exact'],'max_support':max(len(word(k)) for k,c in corr.items() if c),'python':platform.python_version(),'external_solver':'none'}
    (ROOT/'drude_r8.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CERTIFIED',result['exact'],result['upper'],flush=True)
if __name__=='__main__':run()
