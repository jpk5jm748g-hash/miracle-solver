"""Verified ground energy of the piecewise-linear frozen-path model on [-0.08,0.08] A.
Artificial Dirichlet boundary; NOT a physical full-material anharmonic free energy.
Uses exact rational trigonometric enclosures, exact LDL inertia, and a tail bound.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,zipfile,hashlib,numpy as np
from r007_pairing_verify import P0,P1,floor,ceil
ROOT=Path(__file__).resolve().parent
S=10**12; N=24
EV=F('13.605693122994'); HB=F('1.054571817e-34'); U=F('1.66053906660e-27'); J=F('1.602176634e-19'); m=F('12.011')*U/2; L=F('0.16')*F('1e-10')
KIN=HB**2/(2*m*L**2*J)
def sqrt_bounds(x):
    scale=10**18; r=isqrt(floor(x*scale**2));return F(r,scale),F(r+1,scale)
lo,hi=sqrt_bounds(F(2)); c2=(lo/2,hi/2); c1=(sqrt_bounds((2+lo)/4)[0],sqrt_bounds((2+hi)/4)[1]); c3=(sqrt_bounds((2-hi)/4)[0],sqrt_bounds((2-lo)/4)[1])
C=[(F(1),F(1)),c1,c2,c3,(F(0),F(0))]
def cos8(k):
    k=k%16
    if k>8:k=16-k
    if k>4:
        a,b=C[8-k];return -b,-a
    return C[k]
def scaleiv(v,a):
    x,y=v;return min(x*a,y*a),max(x*a,y*a)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def divpos(a,b):
    z=[x/y for x in a for y in b];return min(z),max(z)
def make_head(u,V):
    c=[(sum((u[j+1]-u[j])*(V[j+1]+V[j])/2 for j in range(len(u)-1)),)*2]
    for k in range(1,2*N+1):
        r=(F(0),F(0))
        for j in range(len(u)-1):
            slope=(V[j+1]-V[j])/(u[j+1]-u[j]);r=add(r,scaleiv(sub(cos8(int(8*u[j+1])*k),cos8(int(8*u[j])*k)),slope))
        c.append(divpos(r,(k*k*P0,k*k*P1)))
    mid=np.zeros((N,N),dtype=object);err=np.zeros_like(mid)
    for i in range(N):
        for j in range(N):
            r=sub(c[abs(i-j)],c[i+j+2]);
            if i==j:r=add(r,(KIN*(i+1)**2*P0,KIN*(i+1)**2*P1))
            l,h=floor(S*r[0]),ceil(S*r[1]);mid[i,j]=(l+h)//2;err[i,j]=max(mid[i,j]-l,h-mid[i,j])
    assert np.array_equal(mid,mid.T) and np.array_equal(err,err.T)
    return mid,err

def inertia(H):
    # Exact fraction-free symmetric elimination. Signs of successive pivots of
    # the LDL decomposition equal signs of successive leading minors' ratios.
    a=[list(map(int,row)) for row in H];prev=1;neg=0
    for k in range(len(a)):
        p=a[k][k];assert p!=0
        neg+=int(p*prev<0)
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                q,r=divmod(a[i][j]*p-a[i][k]*a[k][j],prev);assert r==0;a[i][j]=a[j][i]=q
        prev=p
    return neg

def calc(rows,cut=70):
    rows=[r for r in rows if r['cut_Ry']==cut];d={F(r['dx_A']):r['energy_Ry'] for r in rows};x=sorted(d);assert len(x)==7
    u=[(v+F('.08'))/F('.16') for v in x];assert all((8*v).denominator==1 for v in u)
    V=[(d[z]-d[F(0)])*EV for z in x];assert min(V)==0
    H,E=make_head(u,V);err=max(sum(int(z) for z in row) for row in E);I=np.eye(N,dtype=object)
    ee=np.linalg.eigvalsh(np.array(H,float)/S)
    # Verify each numerical proposal by exact inertia, not trusting float eigenvalues.
    tail=KIN*(N+1)**2*P0+min(V);c=(max(V)-min(V))/2;out=[]
    for j in range(6):
        a=int(np.floor(ee[j]*S))-err-100;b=int(np.ceil(ee[j]*S))+err+100
        assert inertia(H-(a+err)*I)==j and inertia(H-(b-err)*I)==j+1
        low=F(a,S);upper=F(b,S);assert tail>upper
        # H >= diag(A-eps I, (tail-c^2/eps)I), Young's inequality.
        eps=F(ceil(S*c*c/(tail-upper)),S); assert eps>0 and tail-c*c/eps>=upper
        out.append(dict(level=j,head_lower=str(low),head_upper=str(upper),lower_eV=str(low-eps),upper_eV=str(upper),lo=float(low-eps),hi=float(upper),tail_correction_eV=float(eps)))
    return dict(a_A=float(rows[0]['a_A']),cut_Ry=cut,kinetic_prefactor_eV=str(KIN),N=N,interpolant_points=[[str(v),str(w)] for v,w in zip(x,V)],integer_row_error=int(err),potential_range_eV=float(max(V)),levels=out)

def main():
    results=[]
    for aid,digest in [(16589644710,'a2d764f8d30e5e56e9292078e02faccf1a4ce22ad95ffe6ff14bfe2e74119194'),(16590693109,'d29c5d6e16de41dc47f94be0f121554f387d06dccfedf8402b31695329e58a33')]:
        p=ROOT/f'github-actions-artifact-{aid}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
        with zipfile.ZipFile(p) as z:r=calc(json.loads(z.read('results.json'),parse_float=F))
        r.update(artifact=aid,sha256=digest);results.append(r);print(r['a_A'],[(v['lo'],v['hi']) for v in r['levels']])
    (ROOT/'r009_frozen_nuclear.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
