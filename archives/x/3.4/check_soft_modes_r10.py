#!/usr/bin/env python3
"""Independent construction of actual Pauli orbit vectors and their commutator.
Does not use the Gram kernel calculation to construct the vectors.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from check_r5 import act,pack,dot
import json
ROOT=Path(__file__).resolve().parent
# Each local density word is (offset, tuple, coefficient).
H=((-1,(3,3),1),(0,(1,),2),(0,(3,),1),(0,(3,3),1))
I=((0,(2,3),2),(0,(3,2),-2))
def f(L,r,s):
    def t(n):return max(0,L-abs(n-2*L))
    return t(r)*t(s-3*L)-t(s)*t(r-3*L)
def construct(L,which=None):
    out=defaultdict(int)
    templates=list(product(*[I if i==which else H for i in range(3)]))
    dirs=((-1,0),(1,-1),(0,1))
    for r in range(L-1,6*L+2):
        for s in range(L-1,6*L+2):
            w=f(L,r,s)
            if which is not None:
                a,b=dirs[which];w=f(L,r+a,s+b)-w
            if not w:continue
            for ts in templates:
                shifts=[x+q[0] for x,q in zip((0,r,r+s),ts)];lo=min(shifts)
                X=Z=0;v=w
                for sh,(_,word,c) in zip(shifts,ts):
                    x,z=pack(word);X|=x<<(sh-lo);Z|=z<<(sh-lo);v*=c
                assert X|Z and (X|Z)&1
                out[(X,Z)]+=v
    return {k:v for k,v in out.items() if v}
def reverse(k):
    x,z=k;n=(x|z).bit_length();return int(f'{x:0{n}b}'[::-1],2),int(f'{z:0{n}b}'[::-1],2)
def main():
    data=json.loads((ROOT/'soft_modes_r10.json').read_text());result=[]
    for L in (6,8):
        rec=next(r for r in data['records'] if r['L']==L);P=construct(L);n=dot(P,P)
        assert n==rec['norm_squared']
        assert all(P.get(reverse(k),0)==-v for k,v in P.items())
        assert all((x&z).bit_count()%2==0 for x,z in P)
        C=[construct(L,i) for i in range(3)];A=act(P);D=defaultdict(int)
        for i,Q in enumerate(C):
            assert dot(Q,Q)==rec['channel_norms_squared'][i]
            for R in C[:i]:assert dot(Q,R)==0
            for k,v in Q.items():D[k]+=v
        # Physical continuity sign checked directly, coefficient by coefficient.
        assert A=={k:v for k,v in D.items() if v}
        assert dot(A,A)==rec['generator_norm_squared']
        result.append({'L':L,'density_terms':len(P),'derivative_terms':len(A),'exact_norm_squared':n,'exact_generator_norm_squared':dot(A,A),'status':'PASS'})
        print(result[-1],flush=True)
    (ROOT/'independent_soft_modes_r10.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
