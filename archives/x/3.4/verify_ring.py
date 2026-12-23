#!/usr/bin/env python3
"""Independent exact bitmask Pauli ring check, no translation canonicalization."""
from pathlib import Path
from collections import defaultdict
import json
ROOT=Path(__file__).resolve().parent
N=26
H=[]; J=defaultdict(int)
for i in range(N):
    a=1<<i; b=1<<((i+1)%N)
    H.extend([(0,a|b,2),(a,0,2),(0,a,1)]) # twice Hamiltonian coefficients
    J[(a,a|b)]+=1 # Y_i Z_{i+1}
    J[(b,a|b)]-=1 # Z_i Y_{i+1}

def act(P):
    R=defaultdict(int)
    for (x,z),c in P.items():
        yz=(x&z).bit_count()
        for u,v,w in H:
            # [P(u,v),P(x,z)] nonzero iff symplectic parity is odd
            if ((u&z).bit_count()+(v&x).bit_count())%2==0: continue
            a=u^x; b=v^z
            ph=((u&v).bit_count()+yz-(a&b).bit_count()+2*(v&x).bit_count())%4
            assert ph in (1,3)
            R[(a,b)]+=(-1 if ph==1 else 1)*w*c
    return {k:v for k,v in R.items() if v}

def main():
    P=dict(J); vals=[]; sizes=[]
    for r in range(11):
        norm=sum(v*v for v in P.values()); assert norm%N==0
        vals.append(norm//N); sizes.append(len(P))
        if r<10: P=act(P)
    expected=json.loads((ROOT/'verification_r2.json').read_text())['moments']
    assert vals==expected,(vals,expected)
    out={'status':'PASS: all eleven exact moments independently matched','ring_sites':N,'moments':vals,'nonzero_pauli_strings':sizes}
    (ROOT/'ring_verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
