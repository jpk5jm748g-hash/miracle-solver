"""Exact rational WS interpolation of the downloaded diamond IFCs.
Impose translational ASR by a uniform correction to the discrete IFC blocks.
The Born effective charge entries in these files are printed zero, so no
nonanalytic polar term is included. Coefficients are exact printed decimals.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from pathlib import Path
import numpy as np, zipfile, json, hashlib
ROOT=Path(__file__).resolve().parent
ART=[(15576786678,'7622de66d76bd9cf48a03e5536d2182466401e2ab1ca841ec0614a108e0c51bd'),(15576912330,'da47ddbb78c6200fb7fa46198c65703cd2b65081eaa8a1dfa86d17314bb0ef3e')]
# coordinates in quarters of conventional cubic lattice length
A=np.array([[-2,0,2],[0,2,2],[-2,2,0]],dtype=int)
tau=np.array([[0,0,0],[-1,1,1]],dtype=int)
E=list(product(range(2),repeat=3)); R=list(product(range(-1,2),repeat=3))
S=np.block([[np.eye(3,dtype=int),np.eye(3,dtype=int)],[np.eye(3,dtype=int),-np.eye(3,dtype=int)]])

def parse(aid,digest):
    p=ROOT/f'github-actions-artifact-{aid}.zip'; assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        lines=z.read('ref.fc').decode().splitlines(); k=next(i for i,x in enumerate(lines) if x.split()==['2','2','2']); i=k+1
        # Effective charge blocks: all zero at stored precision for the neutral diamond structure.
        assert all(F(x)==0 for line in lines[9:k] if len(line.split())==3 for x in line.split())
        blocks={}
        for _ in range(36):
            p,q,a,b=[int(x)-1 for x in lines[i].split()];i+=1
            for _ in range(8):
                x,y,z,v=lines[i].split();i+=1;blocks[(p,q,a,b,(int(x)-1,int(y)-1,int(z)-1))]=F(v)
        assert len(blocks)==288
    d0=np.zeros((6,6),object)
    for (p,q,a,b,m),v in blocks.items():d0[3*a+p,3*b+q]+=v
    ar=d0@np.concatenate([np.eye(3,dtype=int),np.eye(3,dtype=int)])
    r=ar[0,0]; assert np.array_equal(ar,np.concatenate([np.eye(3,dtype=int),np.eye(3,dtype=int)])*r)
    # QE crystal-ASR numerical comparison; exactly enforce acoustic sum rule on printed numbers.
    co=defaultdict(lambda:np.zeros((6,6),object))
    for (p,q,a,b,m),v in blocks.items():
        if p==q:v-=r/16
        cand=[]
        for l in product(range(-2,3),repeat=3):
            n=np.array(m)+2*np.array(l); dr=n@A+tau[b]-tau[a]; cand.append((int(dr@dr),tuple(int(x) for x in n)))
        d=min(x[0] for x in cand); ws=[n for e,n in cand if e==d]
        # A A^T >= 4 I; any excluded shift has |n| >= 5 and
        # |nA+tau_b-tau_a| >= 10-sqrt(3)>8. Candidate d<64.
        assert d<64
        assert all(max(abs(x) for x in n)<=1 for n in ws)
        for n in ws:co[n][3*a+p,3*b+q]+=v/len(ws)
    co={r:co[r] for r in R}
    assert all(np.array_equal(co[r],co[tuple(-x for x in r)].T) for r in R)
    D0=sum(co.values()); assert not np.any(D0@np.concatenate([np.eye(3,dtype=int),np.eye(3,dtype=int)]))
    return co,ar[0,0]

def freq(co,u):
    ns=np.array(list(co)); cs=np.array(list(co.values()),float)
    d=np.einsum('r,rij->ij',np.exp(2j*np.pi*ns@u),cs);e=np.linalg.eigvalsh(d)
    return np.sign(e)*np.sqrt(abs(e)/10947.356803978071)*109737.31568539

def ldlt(A):
    n=len(A); M=[[F(x) for x in row] for row in A]; piv=[]
    for j in range(n):
        d=M[j][j]; assert d>0,(j,d); piv.append(d)
        for i in range(j+1,n):
            for k in range(i,n):
                M[k][i]-=M[k][j]*M[i][j]/d
                M[i][k]=M[k][i]
    return piv

def convex_certificate(co):
    # S is nonsingular; using S^T D S avoids irrational normalizations.
    d={}
    for e in E:
        d[e]=S.T@sum(((-1)**(sum(x*y for x,y in zip(e,r))%2))*c for r,c in co.items())@S
    # Negative integer powers also give exact sign (avoid float from (-1)**negative).
    return d

if __name__=='__main__':
    for aid,digest in ART:
        co,r=parse(aid,digest); print(aid,'asr residual',r)
        for u in [[0,0,0],[.25,0,0],[.5,0,0],[.5,.5,.5]]: print(u,freq(co,u))
