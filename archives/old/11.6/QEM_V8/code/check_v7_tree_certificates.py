"""Independent certificate replay: Python standard library only, exact fractions."""
import json
from fractions import Fraction as F
from pathlib import Path

def m(a=0,b=0,d=0):return (F(a),F(b),F(d))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def scale(a,x):return tuple(a*t for t in x)
def psd(x):a,b,d=x;return a>=0 and d>=0 and a*d>=b*b

def check(c):
    N=c['N'];e=F(c['eta']);q=1-e;budget=F(c['budget']);lam=F(c['lambda']);assert lam>=0
    internal=sorted(c['M'],key=lambda h:(len(h),h));leaves=sorted(c['leaf_r']);assert len(internal)==2**N-1 and len(leaves)==2**N
    G={'':m(1)};cost=F(0)
    for h in internal:
        a,b,d=M=tuple(map(F,c['M'][h]));assert psd(M) and psd(sub(G[h],M))
        cost+=a;G[h+'0']=add(sub(G[h],M),scale(e,(a,a+b,a+2*b+d)));G[h+'1']=scale(q,M)
    assert cost<=budget and cost==F(c['cost']);assert sum(G[h][0] for h in leaves)==1
    # Only strictly positive branches contribute to pointwise SLD QFI.
    lo=4*sum(d-b*b/a if a else 0 for a,b,d in (G[h] for h in leaves));assert lo==F(c['lower'])
    L={}
    for h in leaves:
        r=F(c['leaf_r'][h]);L[h]=m(r*r,-r,1)
    for h in reversed(internal):
        a,b,d=L[h+'0'];H=sub(add(sub(scale(e,(a+2*b+d,b+d,d)),(a,b,d)),scale(q,L[h+'1'])),m(lam));Y=tuple(map(F,c['Y'][h]));assert psd(Y) and psd(sub(Y,H));L[h]=add(L[h+'0'],Y)
    up=4*(L[''][0]+lam*budget);assert lo<=up and up==F(c['upper']);print(N,float(lo),float(up),float(up-lo),'PASS')
if __name__=='__main__':
    for c in json.loads((Path(__file__).resolve().parents[1]/'data/v7_tree_certificates.json').read_text()):check(c)
