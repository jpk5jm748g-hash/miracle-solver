"""Exact integer verification of dyadic MPS candidates; float QR/SVD is untrusted."""
from fractions import Fraction as F
from math import isqrt, tan
from mps import product_mps, one_gate, two_gate, X, Z, expm, np, DATA, write_csv
import json
D=2**35; G=2**38; R=10**12

def sqrtup(f):
    assert f>=0
    f=f*R*R; n=-(-f.numerator//f.denominator); a=isqrt(n)
    return F(a+(a*a<n),R)
def gate(x):
    q=round(tan(float(x)/2)*G); u=F(q,G); assert 0<=u<=1
    a=sum(((-1)**j*u**(2*j+1)/F(2*j+1) for j in range(4)),F(0))
    err=abs(x-2*a)+2*u**9/9
    return G*G-q*q,2*q*G,G*G+q*q,err

def ints(A):
    conv=lambda x:np.vectorize(int,otypes=[object])(np.rint(x*D))
    return [(conv(a.real),conv(a.imag)) for a in A]
def cmul(a,b):
    ar,ai=a;br,bi=b
    return ar@br-ai@bi,ar@bi+ai@br
def cadd(a,b):return (a[0]+b[0],a[1]+b[1])
def cscale(a,c,s):return (c*a[0]-s*a[1],s*a[0]+c*a[1])
def adj(a):return a[0].T,-a[1].T
def scalar():return (np.array([[1]],dtype=object),np.array([[0]],dtype=object))
def sl(a,s):return a[0][:,s,:],a[1][:,s,:]
def normobs(A, site=None):
    E=scalar()
    for i,a in enumerate(A):
        T=[cmul(cmul(adj(sl(a,s)),E),sl(a,s)) for s in [0,1]]
        E=cadd(T[0],cscale(T[1],-1 if i==site else 1,0))
    assert E[1][0,0]==0
    return F(int(E[0][0,0]),D**(2*len(A)))
def overlap(B,A,g,j,symmetric=False):
    cg,sg,dg,_=g; cj,sj,dj,_=j; E=None
    for b,a in zip(B,A):
        T=[]
        for s in [0,1]:
            v=cadd(cscale(sl(a,s),cg,0),cscale(sl(a,1-s),0,-sg))
            if E is None: W=scalar()
            else: W=cadd(cscale(E[0],cj,-sj*(1 if s==0 else -1)),cscale(E[1],cj,-sj*(-1 if s==0 else 1)))
            bra=cadd(cscale(sl(b,s),cg,0),cscale(sl(b,1-s),0,sg)) if symmetric else sl(b,s)
            T.append(cmul(cmul(adj(bra),W),v))
        E=T
    out=cadd(*E)
    return F(int(out[0][0,0]),D**(2*len(A))*dg**(len(A)*(2 if symmetric else 1))*dj**(len(A)-1))
def run(n=32,chi=8,steps=40,symmetric=False):
    dt=F(3,100); g0=F(17,100); j0=F(31,100); g=gate(dt*g0/(2 if symmetric else 1)); j=gate(dt*j0)
    A=product_mps(n); a=ints(A); na=normobs(a); assert na==1
    U=expm(-1j*float(dt*g0/(2 if symmetric else 1))*X); V=expm(-1j*float(dt*j0)*np.kron(Z,Z))
    res=F(0); rows=[]; snapshots={}; gateerr=n*g[3]*(2 if symmetric else 1)+(n-1)*j[3]
    for step in range(1,steps+1):
        for i in range(n):one_gate(A,i,U)
        for i in range(n-1):two_gate(A,i,V,chi)
        if symmetric:
            for i in range(n):one_gate(A,i,U)
        b=ints(A); nb=normobs(b); ov=overlap(b,a,g,j,symmetric)
        sq=na+nb-2*ov; assert sq>=0
        e=sqrtup(sq); res+=e
        trotter=step*dt**3*(16*(n-1)*g0*g0*j0/8+16*(n-1)*g0*j0*j0/12) if symmetric else step*dt*dt*4*(n-1)*g0*j0/2
        total=res+step*gateerr+trotter
        ob=normobs(b,n//2); normup=sqrtup(nb); obrad=(1+normup)*total
        rows.append(dict(step=step,time=float(step*dt),norm_squared=float(nb),residual_upper=float(e),sum_residual_upper=float(res),gate_angle_bound=float(step*gateerr),trotter_bound=float(trotter),state_bound=float(total),observable=float(ob),observable_bound=float(obrad)))
        snapshots.update({f'{step}_{i}_{r}':np.asarray(v,dtype=np.int64) for i,p in enumerate(b) for r,v in enumerate(p)})
        a=b;na=nb
        if step%10==0:print('verified step',step,flush=True)
    tag='rigorous_strang' if symmetric else 'rigorous_mps'
    write_csv(tag+'.csv',rows)
    lo=(ob-obrad)*R; hi=(ob+obrad)*R
    result=dict(n=n,chi=chi,steps=steps,dyadic_denominator=D,cayley_denominator=G,gate_g=[int(v) for v in g[:3]],gate_j=[int(v) for v in j[:3]],gate_error_per_step=str(gateerr),residual_upper_sum=str(res),trotter_bound=str(trotter),norm_upper=str(normup),state_bound=str(total),observable_bound=str(obrad),observable_interval=[str(F(lo.numerator//lo.denominator,R)),str(F(-(-hi.numerator//hi.denominator),R))],float_summary=rows[-1],provenance='Exact integer tensor contractions of rationalized synthetic candidates; not hardware data.')
    np.savez_compressed(DATA/(tag+'_trajectory.npz'),**snapshots)
    (DATA/(tag+'.json')).write_text(json.dumps(result,indent=2));print(rows[-1],flush=True)
if __name__=='__main__':
    import sys
    run(symmetric='--strang' in sys.argv)
