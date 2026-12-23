#!/usr/bin/env python3
"""Independent Gaussian-integer bitmask commutators, exact residual checks."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json,sys
from check_r5 import pack
from verify_r9 import certify,params,words,col,transitions,S,J
ROOT=Path(__file__).resolve().parent

def bits(s):
    x,z=pack(s);x<<=1;z<<=1;n=(x|z).bit_length();yz=(x&z).bit_count()
    for i in range(n):
        for u,v,w in ((0,3<<i,2),(1<<i,0,2),(0,1<<i,1)):
            if ((u&z).bit_count()+(v&x).bit_count())%2==0:continue
            a,b=u^x,v^z;ph=((u&v).bit_count()+yz-(a&b).bit_count()+2*(v&x).bit_count())%4
            assert ph in (1,3);off=((a|b)&-(a|b)).bit_length()-1;a>>=off;b>>=off
            t=tuple((0,1,3,2)[((a>>j)&1)+2*((b>>j)&1)] for j in range((a|b).bit_length()))
            yield t,off-1,(-1 if ph==1 else 1)*w

def main():
    # independent transition checks; norm bound for every tested left/right growth map
    n=0;ext=0
    for s in words(7):
        assert sorted(transitions(s))==sorted(bits(s));n+=1
        for t,shift,w in bits(s):
            assert abs(len(s)-len(t))<=1
            if len(t)==len(s)+1:
                assert shift in (-1,0) and abs(w)==2;ext+=1
    data=json.loads((ROOT/'trials_r9.json').read_text());assert data['scale']==S
    cnt=0
    for r in data['records']:
        q=r['q'];z=F(r['z']);x={tuple(map(int,s)):tuple(c) for s,c in r['trial'].items()}
        l,u,g=certify(x,q,z,bits)
        assert (l,u,g)==tuple(F(r[key]) for key in ('raw_lower_exact','raw_upper_exact','raw_gap_exact'))
        # independent full complex matrix check of C h = 0, skew adjoint finite rank correction
        a,b,d,D,rank,chi,p=params(q)
        h={(3,3):(d+a,-b),(1,):(2*d,0),(3,):(d,0)}
        from verify_r9 import apply
        assert not apply(h,params(q),bits)
        cnt+=1
    out={'status':'PASS','word_transition_checks':n,'span_growth_transitions':ext,'exact_trial_residual_checks':cnt,'basis':'independent symplectic bitmask commutator; same exact gap formula','python':sys.version,'external_solver':None}
    (ROOT/'independent_r9.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':main()
