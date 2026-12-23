"""Exact rational residual certificate at E=23/20, N=20.
Floating point proposes an inverse and solve; all acceptance inequalities use
Python integer/Fraction operations, including rational square-root bounds.
The model coefficients are the exact decimals in verify_r03.py, not rounded
binary floating inputs. No external solver.
"""
import numpy as np
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
Q=10**18; SQ=10**32
class I:
    def __init__(self,a,b=None): self.a=F(a); self.b=F(a if b is None else b)
    def __add__(self,o):
        o=co(o); return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self): return I(-self.b,-self.a)
    def __sub__(self,o): return self+-co(o)
    def __rsub__(self,o): return co(o)+-self
    def __mul__(self,o):
        o=co(o); p=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b]; return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=co(o); assert o.a*o.b>0; return self*I(1/o.b,1/o.a)
def co(x): return x if isinstance(x,I) else I(x)
def sqlo(x,q=SQ): return isqrt(x.numerator*q*q//x.denominator)
def sqrt(x):
    x=co(x); assert x.a>=0; return I(F(sqlo(x.a),SQ),F(sqlo(x.b)+1,SQ))
def ceil_sqrt_frac(x,q=SQ):
    return F(sqlo(x,q)+1,q)
def roundi(x): return round(x*Q)
def grid(a):
    arr=np.zeros(a.shape,dtype=object); err=F(0)
    for ix in np.ndindex(a.shape):
        t=co(a[ix]); v=roundi((t.a+t.b)/2); arr[ix]=v; rad=max(abs(t.a-F(v,Q)),abs(t.b-F(v,Q))); err+=rad*rad
    return arr,err
def fromfloat(a): return np.array([round(F(float(v))*Q) for v in a.ravel()],dtype=object).reshape(a.shape)
def norm(r,i,den=Q):
    x=sum(v*v for v in r.ravel())+sum(v*v for v in i.ravel()); return F(isqrt(x)+1,den)
def mul(ar,ai,br,bi): return ar@br-ai@bi,ar@bi+ai@br
def rmat(r,i): return (r.astype(float)+1j*i.astype(float))/Q

def main():
    E=F(23,20); N=20; d=8; D=d*(N+1); w=F(11,20); b=F(3,2); v=F(9,10)
    coords=np.array([[0,0,0],[10,2,5],[-4,12,8],[7,6,16]],dtype=object)
    center=[sum(coords[:,k]) for k in range(3)]; q=[[4*int(row[k])-int(center[k]) for k in range(3)] for row in coords]
    hr=np.zeros((d,d),dtype=object); hi=np.zeros_like(hr)
    for a in range(4):
        for s in range(2): hr[2*a+s,2*a+s]=F(13*a,100)
    for a in range(4):
        for c in range(a+1,4):
            x,y,z=q[a]; X,Y,Z=q[c]; cross=[y*Z-z*Y,z*X-x*Z,x*Y-y*X]; zlen=sqrt(sum(t*t for t in cross)); ux,uy,uz=[I(F(19,100)*t)/zlen for t in cross]
            rr=[[-F(7,10),uy],[-uy,-F(7,10)]]; ii=[[uz,ux],[ux,-uz]]
            for s in range(2):
                for t in range(2):
                    hr[2*a+s,2*c+t]=rr[s][t];hr[2*c+t,2*a+s]=rr[s][t]
                    hi[2*a+s,2*c+t]=ii[s][t];hi[2*c+t,2*a+s]=-ii[s][t]
    ar=np.zeros((D,D),dtype=object); ai=np.zeros_like(ar); cols=[]; B=[F(3,50),F(3,10),F(-33,200),F(21,200)]
    for n in range(N+1):
        z=E-w*n; a0=n*d
        for s in range(d):
            for t in range(d):
                ar[a0+s,a0+t]=-hr[s,t]+(z if s==t else 0); ai[a0+s,a0+t]=-hi[s,t]
        if abs(z)<2*b:
            re=z/(2*b*b); im=-sqrt(4*b*b-z*z)/(2*b*b); wc=sqrt(-2*im)*v; cols.append((n,wc))
        else:
            re=I(2)/(I(z)+(1 if z>0 else -1)*sqrt(z*z-4*b*b)); im=I(0)
        for s in [0,1,6,7]:
            ar[a0+s,a0+s]=ar[a0+s,a0+s]-v*v*re; ai[a0+s,a0+s]=ai[a0+s,a0+s]-v*v*im
        if n<N:
            for s in range(d):
                val=-sqrt(n+1)*B[s//2]; ar[a0+s,a0+d+s]=val; ar[a0+d+s,a0+s]=val
    WL=np.zeros((D,2),dtype=object); WR=np.zeros((D,2*len(cols)),dtype=object)
    for i,(n,wc) in enumerate(cols):
        if n==0: WL[0,0]=wc; WL[1,1]=wc
        WR[n*d+6,2*i]=wc; WR[n*d+7,2*i+1]=wc
    A,ea=grid(ar); C,ec=grid(ai); eA=ceil_sqrt_frac(ea+ec); L,el=grid(WL); R,er=grid(WR); eL=ceil_sqrt_frac(el); eR=ceil_sqrt_frac(er)
    M=rmat(A,C); inv=np.linalg.inv(M); Br,Bi=fromfloat(inv.real),fromfloat(inv.imag)
    pr,pi=mul(A,C,Br,Bi); rr=np.eye(D,dtype=object)*Q**2-pr; ri=-pi
    # np.eye(dtype=object) creates Python ints; all arithmetic remains exact.
    bnorm=norm(Br,Bi); res=norm(rr,ri,Q**2)+eA*bnorm; assert res<1
    invbound=bnorm/(1-res); invdiff=bnorm*res/(1-res)
    X=np.linalg.solve(M,L.astype(float)/Q); Xr,Xi=fromfloat(X.real),fromfloat(X.imag); xnorm=norm(Xr,Xi)
    pr,pi=mul(A,C,Xr,Xi); rhs=L*Q; xres=norm(rhs-pr,-pi,Q**2)+eA*xnorm+eL; xerr=invbound*xres
    # Each 2x2 hopping norm = sqrt(.7^2+.19^2) < .726; block row sum <=2.568.
    hnorm=F(2568,1000); assert F(726,1000)**2>F(7,10)**2+F(19,100)**2
    gap=w*(N+1)/2-hnorm-2*F(3,10)**2/w-v*v/b-E; assert gap>0
    kappa=F(N+1)*F(3,10)**2/gap
    Ynorm=norm(Br[:,-d:],Bi[:,-d:])+invdiff; Ytail=norm(Br[-d:,-d:],Bi[-d:,-d:])+invdiff
    contraction=kappa*Ytail; assert contraction<1
    xtail=norm(Xr[-d:,:],Xi[-d:,:])+xerr
    # W_R has orthogonal columns with norm <= sqrt(2 v^2/b) < 2.
    assert 2*v*v/b<4
    t_tail=2*Ynorm*kappa*xtail/(1-contraction)
    t_finite=2*xerr+eR*xnorm
    terr=t_tail+t_finite
    # The proposed T0=-i R^T X has entries with denominator Q^2.
    tr=R.T@Xi; ti=-R.T@Xr
    g=F(sum(x*x+y*y for x,y in zip(tr.ravel(),ti.ravel())),Q**4)
    s=F(sum((1 if k%2==0 else -1)*(tr[k,l]**2+ti[k,l]**2) for k in range(tr.shape[0]) for l in range(2)),Q**4)
    dg=(3+terr)*terr; assert g>dg and s>dg
    plo=(s-dg)/(g+dg); phi=(s+dg)/(g-dg)
    assert plo>F(32074970,10**8) and phi<F(32074971,10**8)
    def lower(x,p=16): return str(F(x.numerator*10**p//x.denominator,10**p))
    def upper(x,p=16): return str(F(-(-x.numerator*10**p//x.denominator),10**p))
    out=dict(method='exact integer/Fraction residual, sqrt enclosures via isqrt, float proposal only',E='23/20',N=N,dimension=D,grid_denominator=str(Q),sqrt_denominator=str(SQ),matrix_error_upper=upper(eA,20),inverse_residual_upper=upper(res,20),inverse_bound_upper=upper(invbound),solve_error_upper=upper(xerr,20),tail_gap_lower=lower(gap),tail_contraction_upper=upper(contraction),transmission_amplitude_error_upper=upper(terr,20),g_interval=[lower(g-dg),upper(g+dg)],P_interval=[lower(plo),upper(phi)],coarse_decimal_P_interval=['0.32074970','0.32074971'],status='PASS')
    print(json.dumps(out,indent=2)); (ROOT/'verification/r03_exact_peak.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': main()
