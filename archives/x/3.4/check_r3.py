#!/usr/bin/env python3
"""Independent standard-library-only bitmask certificate checker."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import csv,json
ROOT=Path(__file__).resolve().parent

def pack(s):
 x=z=0
 for i,u in enumerate(s):
  x|=(u in (1,2))<<i;z|=(u in (2,3))<<i
 return x,z

def act(P):
 out=defaultdict(int)
 for (x,z),c in P.items():
  x<<=1;z<<=1;n=(x|z).bit_length();yz=(x&z).bit_count()
  for i in range(n):
   for u,v,w in ((0,3<<i,2),(1<<i,0,2),(0,1<<i,1)):
    if ((u&z).bit_count()+(v&x).bit_count())%2==0:continue
    a,b=u^x,v^z;ph=((u&v).bit_count()+yz-(a&b).bit_count()+2*(v&x).bit_count())%4
    assert ph in (1,3);shift=((a|b)&-(a|b)).bit_length()-1
    out[(a>>shift,b>>shift)]+=(-1 if ph==1 else 1)*w*c
 return {k:v for k,v in out.items() if v}
J={pack((2,3)):1,pack((3,2)):-1};P=J.copy();s=[]
for i in range(19):
 s.append(sum(v*v for v in P.values()))
 if i<18:P=act(P)
assert s==json.loads((ROOT/'verification_r3.json').read_text())['moments']
trials=json.loads((ROOT/'trials_r3.json').read_text());rows=list(csv.DictReader((ROOT/'local_r3.csv').open()));assert len(trials)==len(rows)
for t,row in zip(trials,rows):
 X={};scale=t['scale'];eta=F(t['eta']);kind=t['kind']
 for st,c in t['coefficients'].items():
  st=tuple(map(int,st));assert st<st[::-1] and len(st)<=t['support'];X[pack(st)]=c;X[pack(st[::-1])]=-c
 A=act(X);norm=lambda a:F(sum(v*v for v in a.values()),scale**2)
 if kind=='lower':v=eta*(2*F(sum(c*X.get(k,0) for k,c in J.items()),scale)-eta**2*norm(X)-norm(A))
 else:
  R={k:-v for k,v in A.items()}
  for k,c in J.items():R[k]=R.get(k,0)+scale*c
  v=norm(R)+eta**2*norm(X)
  if eta:v/=eta
 assert v==F(t['exact'])==F(row['exact'])
res={'status':'PASS: independent exact bitmask algebra','moments':len(s),'rational_trial_certificates':len(trials),'max_support':max(t['support'] for t in trials)}
(ROOT/'independent_r3.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
