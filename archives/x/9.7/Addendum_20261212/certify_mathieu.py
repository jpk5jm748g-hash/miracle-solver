"""Exact rational primal/dual enclosures. SciPy proposes witnesses only."""
from fractions import Fraction as R
import numpy as np, json, math, pathlib
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
P=pathlib.Path(__file__).resolve().parent
N=121

def propose(a,l):
    n=np.arange(-(N//2),N//2+1)+float(a)
    e,v=eigh_tridiagonal(n*n,np.full(N-1,-float(l)/2),select='i',select_range=(0,0))
    w=v[:,0]; return float(e[0]),abs(float(w[1:]@w[:-1])),w

def ldlt(a,l,z):
    ns=[R(n)+a for n in range(-(N//2),N//2+1)]
    t0=min((ns[0]-1)**2,(ns[-1]+1)**2); d=t0-l-z
    if d<=0:return False
    off=(l/2)**2; S=10**35; p=None
    for i,n in enumerate(ns):
        q=n*n-z-(off/d if i in (0,N-1) else 0)
        if p is not None:q-=off/p
        p=R(q.numerator*S//q.denominator,S)
        if p<=0:return False
    return True

def dual(a,l):
    e,_,_=propose(a,l); step=R(1,10**10)
    z=R(math.floor(e*10**10),10**10)-step
    while not ldlt(a,l,z):
        step*=2;z-=step
        if step>1:raise RuntimeError('tail lower bound too weak')
    return z

def lam(a,c):
    if c<=float(a):return R(0)
    hi=1.
    while propose(a,hi)[1]<c:hi*=2
    x=brentq(lambda l:propose(a,l)[1]-c,1e-8,hi,xtol=1e-11)
    return R(str(round(x,12)))

def primal(a,c_squared):
    c=math.sqrt(float(c_squared))
    if c<=float(a):return a*a
    l=lam(a,c+2e-10); _,_,w=propose(a,l)
    v=[int(round(t*10**16)) for t in w]
    norm=sum(t*t for t in v); coh=abs(R(sum(v[i]*v[i+1] for i in range(N-1)),norm))
    assert coh*coh>=c_squared
    return sum((R(n)+a)**2*t*t for n,t in zip(range(-(N//2),N//2+1),v))/norm

def lower_G(lines,c,mu):
    hull=[]
    for l,z in sorted(set(lines)):
        if hull and hull[-1][0]==l:
            if z<=hull[-1][1]:continue
            hull.pop()
        while hull:
            ll,zz,start=hull[-1]; x=(zz-z)/(l-ll)
            if start is None or x>start:break
            hull.pop()
        if not hull:x=None
        hull.append((l,z,x))
    xs=[R(0),R(1)]+[x for _,_,x in hull if x is not None and 0<x<1]
    b=min(max(z+l*x for l,z in lines)-mu*x*x for x in xs)
    return b+mu*c

def main():
    rows=[]
    for a in (R(0),R(1,2)):
        us=sorted(set([i/200 for i in range(1,199) if i/200>float(a)]+[.985,.99,.992,.994,.995,.996,.997,.998,.999]))
        lines=[(R(0),a*a)]
        for u in us:
            l=lam(a,u)
            if l>10000:continue
            lines.append((l,dual(a,l)))
        for c in map(R,['0','0.1','0.25','0.3','0.5','0.6','0.8','0.9','0.95','0.98','0.99']):
            if c<=a:fl=fu=a*a
            else:
                l=lam(a,float(c));fl=dual(a,l)+l*c;fu=primal(a,c*c)
            if c<=a*a:gl=gu=a*a
            else:
                u=math.sqrt(float(c)); l=lam(a,u); mu=l/R(str(2*u)); gu=primal(a,c)
                for v in (u-.0001,u-.00001,u,u+.00001,u+.0001):
                    if float(a)<v<.999:
                        ll=lam(a,v); lines.append((ll,dual(a,ll)))
                gl=max(2*fl-a*a,a*a,lower_G(lines,c,mu))
            assert fl<=fu and gl<=gu
            rows.append(dict(alpha=float(a),c=float(c),F_lo=float(fl),F_hi=float(fu),G_lo=float(gl),G_hi=float(gu),F_width=float(fu-fl),G_width=float(gu-gl),gap_lower=float(gl-fu),F_lo_exact=str(fl),F_hi_exact=str(fu),G_lo_exact=str(gl),G_hi_exact=str(gu)))
        print('alpha',a,'dual supports',len(lines),flush=True)
    out={'method':'rational Schur complement + outward-rounded rational LDL pivots, rational Rayleigh vectors, convex minorants','N':N,'rows':rows,'max_F_width':max(r['F_width'] for r in rows),'max_G_width':max(r['G_width'] for r in rows),'note':'G brackets at sampled points only; theorem is analytic. Decimal display not used for proof.'}
    (P/'mathieu_certificate.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
if __name__=='__main__':main()
