"""Exact sign certificates for the 64-Matsubara printed-spectrum pairing model."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np,json
ROOT=Path(__file__).resolve().parent
S=10**10;N=64
# Machin's identity with alternating arctangent intervals verifies the pi^2 enclosure.
def atan_bounds(x,n=24):
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,t),max(s,t)
a,b=atan_bounds(F(1,5));c,d=atan_bounds(F(1,239))
p0,p1=16*a-4*d,16*b-4*c
P0,P1=F('9.86960440108'),F('9.86960440110');assert P0<p0*p0<p1*p1<P1

def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def pd_int(H):
    h=[list(map(int,row)) for row in H];prev=1; piv=[]
    for k in range(len(h)):
        p=h[k][k];assert p>0,(k,p);piv.append(p)
        for i in range(k+1,len(h)):
            for j in range(i,len(h)):
                v,r=divmod(h[i][j]*p-h[i][k]*h[k][j],prev);assert r==0
                h[i][j]=h[j][i]=v
        prev=p
    return len(piv)
def verify(modes,T,above):
    rows=[(F(r['weight'])*F(r['lambda_printed']),F(r['w2_Ry2'])) for r in modes if not r['gamma_excluded']]
    t=F(T)*F('0.00008617333262145')/F('13.605693122994');ll=[];hh=[]
    for j in range(2*N):
        lo=sum(l*w/(w+4*t*t*j*j*P1) for l,w in rows);hi=sum(l*w/(w+4*t*t*j*j*P0) for l,w in rows)
        ll.append(floor(S*lo));hh.append(ceil(S*hi))
    chi=[]
    for n in range(N):
        z=(F(T)*(2*n+1))**2
        assert z*P1<=1000**2 or z*P0>1000**2
        chi.append(z*P1<=1000**2)
    H=np.zeros((N,N),dtype=object);D=np.zeros_like(H)
    for n in range(N):
        for m in range(N):
            l=-hh[abs(n-m)]-hh[n+m+1]+int(chi[n] and chi[m])*S//5
            h=-ll[abs(n-m)]-ll[n+m+1]+int(chi[n] and chi[m])*S//5
            if n==m:
                l+=(2*n+1)*S+ll[0]+2*sum(ll[1:n+1]);h+=(2*n+1)*S+hh[0]+2*sum(hh[1:n+1])
            assert l<=h;H[n,m]=(l+h)//2;D[n,m]=max(H[n,m]-l,h-H[n,m])
    assert np.array_equal(H,H.T);e=max(sum(r) for r in D)
    if above:
        # Negative direction in B-A proves lambda_max(K)>1.
        _,v=np.linalg.eigh(np.array(H,float)/S);v=np.array([int(round(z*10**6)) for z in v[:,0]],object)
        q=int(v@H@v+e*(v@v));assert q<0
        return dict(sign='lambda_max>1',integer_error_rowsum=int(e),rayleigh_numerator_upper=str(q),trial_vector=[int(z) for z in v])
    else:
        n=pd_int(H-e*np.eye(N,dtype=int))
        return dict(sign='lambda_max<1',integer_error_rowsum=int(e),positive_fraction_free_pivots=n)
if __name__=='__main__':
    data=json.loads((ROOT/'r006_material_audit.json').read_text())['Al'];out=[]
    for a in data:
        r=next(r for r in a['rows'] if r['width_Ry']==.02)
        for T in [2,4]:
            v=verify(r['modes'],T,a['alat_bohr']==7.5 and T==2)
            out.append(dict(alat_bohr=a['alat_bohr'],T_K=T,N=N,**v));print(a['alat_bohr'],T,{k:x for k,x in v.items() if k!='trial_vector'},flush=True)
    (ROOT/'r007_pairing_certificates.json').write_text(json.dumps(out,indent=2)+'\n')
