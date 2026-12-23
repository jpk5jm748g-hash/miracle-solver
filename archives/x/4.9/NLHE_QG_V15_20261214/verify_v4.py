"""V4: exact rational geometric constants; independent finite-response and gauge checks.
Only the Fraction assertions are interval certificates; numpy checks are diagnostic.
Dimensionless units e=hbar=t0=a=1. Open-box site-local scalar Gaussian disorder.
"""
from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.special import expit
from scipy.linalg import solve_sylvester
import csv

def roots(x, scale=10**30):
    i=isqrt(x.numerator*scale**2//x.denominator)
    a,b=F(i,scale),F(i+1,scale)
    assert a*a<=x<b*b
    return a,b
ml,mh=roots(F(2)); ml+=F(1,500); mh+=F(1,500)
eps=mh*mh-2
loss=(2*eps+eps*eps/4)/(4*ml*ml)
bx=roots(loss/(1-loss))[1]/ml
by=bx*roots(eps)[1]
phase=loss/(1-3*loss/2)
assert loss<F('0.001413') and bx<F('0.02656') and by<F('0.002') and phase<F('0.001416')
print('EXACT RATIONAL CERTIFICATES:')
for name,x in [('overlap deficit upper',loss),('shift x upper',bx),('shift y,z upper',by),('triangle phase upper (rad)',phase)]:
    print(name, x, 'display',float(x))
print('PASS: all directed rational comparisons')

mu=np.sqrt(2)+.002
rng=np.random.default_rng(417)
# Rejection samples on the positive/negative v branches of the exact shell.
ks=[]
while len(ks)<120:
    u,w=rng.uniform(-.1,.1,2); q=mu**2-5+4*np.cos(u)
    if q<=0: continue
    c=3-np.cos(w)-np.sqrt(q)
    if 0<c<1:
        ks.append(np.array([u,rng.choice([-1,1])*np.arccos(c),w]))

def nder(k):
    u,v,w=k; d=np.array([2-np.cos(u),-np.sin(u),3-np.cos(v)-np.cos(w)])
    D=np.array([[np.sin(u),-np.cos(u),0],[0,0,np.sin(v)],[0,0,np.sin(w)]])
    E=np.linalg.norm(d); n=d/E
    return n,(D-(D@n)[:,None]*n)/E

def spinor(k):
    n,_=nder(k)
    z=np.array([1+n[2],n[0]+1j*n[1]])/np.sqrt(2*(1+n[2]))
    # Deliberately k-dependent nontrivial gauge.
    return z*np.exp(1j*(3*k[0]-2*k[1]+4*k[2]+.7*np.sin(k[0]+k[1])))

def jump(a,b):
    na,da=nder(a); nb,db=nder(b); s=(1+na@nb)/2
    return -(da+db)@np.cross(na,nb)/(4*s),s

def independent(a,b):
    ua,ub=spinor(a),spinor(b); h=1e-6
    aa=[]; bb=[]; ph=[]
    for axis in np.eye(3)*h:
        dua=(spinor(a+axis)-spinor(a-axis))/(2*h)
        dub=(spinor(b+axis)-spinor(b-axis))/(2*h)
        aa.append((1j*np.vdot(ua,dua)).real); bb.append((1j*np.vdot(ub,dub)).real)
        ph.append(((np.vdot(ub,dua)+np.vdot(dub,ua))/np.vdot(ub,ua)).imag)
    return np.array(bb)-aa-ph

err=anti=parity=0.; maxjump=np.zeros(3); min_s=1.
for a,b in zip(ks[::2],ks[1::2]):
    j,s=jump(a,b); min_s=min(min_s,s); maxjump=np.maximum(maxjump,abs(j))
    err=max(err,np.max(abs(j-independent(a,b))))
    anti=max(anti,np.max(abs(j+jump(b,a)[0])))
    for axis in range(3):
        r=np.ones(3); r[axis]=-1
        parity=max(parity,np.max(abs(jump(a*r,b*r)[0]-(-1 if axis==0 else 1)*r*j)))
assert err<1e-8 and anti<1e-14 and parity<1e-14
assert min_s>1-float(loss) and maxjump[0]<float(bx) and max(maxjump[1:])<float(by)
print('Side jump: 60 pairs; max gauge FD discrepancy',err,'exchange',anti,'reflection',parity)
print('sample min overlap',min_s,'max abs jump',maxjump)

# Finite open box from the same real-space tight-binding matrices.
sites=np.array(list(np.ndindex(3,2,2)),float); M=len(sites); N=2*M
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]); I=np.eye(2)
H=np.kron(np.eye(M),2*sx+3*sz); lookup={tuple(r):i for i,r in enumerate(sites)}
for a,r in enumerate(sites):
    for axis,T in enumerate([(sx-1j*sy)/2,sz/2,-sz/2]):
        p=r.copy(); p[axis]+=1; b=lookup.get(tuple(p))
        if b is not None:
            H[2*a:2*a+2,2*b:2*b+2]=T; H[2*b:2*b+2,2*a:2*a+2]=T.conj().T
X,Y=[np.diag(np.repeat(sites[:,i]-sites[:,i].mean(),2)) for i in (0,1)]
comm=lambda A,B:A@B-B@A
J=-1j*comm(H,X)/M
beta=20.; sigma=.05; xi=1.
diff=sites[:,None,:]-sites[None,:,:]; cov=sigma**2*np.exp(-np.sum(diff**2,axis=-1)/(2*xi**2)); L=np.linalg.cholesky(cov)

def response(Hd,eta,verify=False):
    en,U=np.linalg.eigh(Hd); Udag=U.conj().T
    y=Udag@Y@U; x=Udag@X@U; j=Udag@J@U; f=np.diag(expit(-beta*(en-mu)))
    diff=en[:,None]-en[None,:]
    R=lambda m,z:z/(m*eta+1j*diff)
    r1=-1j*R(1,comm(y,f)); r2=-1j*R(2,comm(y,r1)); chi=np.trace(j@r2)
    pol=-2*eta/M*np.trace(x@r2)
    assert abs(chi-pol)<1e-11 and abs(chi.imag)<1e-11
    if verify:
        # Independent original-basis Sylvester equations.
        f0=U@f@Udag
        sol=lambda m,z:solve_sylvester(m*eta/2*np.eye(N)+1j*Hd,m*eta/2*np.eye(N)-1j*Hd,z)
        rr1=sol(1,-1j*comm(Y,f0)); rr2=sol(2,-1j*comm(Y,rr1)); chi2=np.trace(J@rr2)
        # Independent velocity-gauge expansion with both Peierls current vertices.
        B=1j*y/eta; D=np.diag(en); H1=comm(B,D); H2=comm(B,H1)/2
        J1=comm(B,j); J2=comm(B,J1)/2
        v1=-1j*R(1,comm(H1,f)); v2=-1j*R(2,comm(H1,v1)+comm(H2,f))
        chi3=np.trace(j@v2+J1@v1+J2@f)
        assert abs(chi-chi2)<1e-10 and abs(chi-chi3)<1e-10
        return chi.real,abs(chi-chi2),abs(chi-chi3),abs(chi-pol)
    return chi.real

Vs=[np.diag(np.repeat(L@rng.standard_normal(M),2)) for _ in range(256)]
rows=[]
for eta in [.05,.1,.2,.5]:
    clean,*_=response(H,eta,True); dirty,e1,e2,e3=response(H+Vs[0],eta,True)
    vals=np.array([response(H+V,eta) for V in Vs])
    B=2*np.linalg.norm(Y,2)**2*np.linalg.norm(J,'fro')*np.sqrt(N)/eta**2
    assert max(abs(vals))<=B
    # Distribution-free 95% confidence radius for iid samples; deliberately not a deterministic enclosure.
    radius=B*np.sqrt(2*np.log(40)/len(vals))
    rows.append([eta,clean,dirty,vals.mean(),vals.std(ddof=1)/np.sqrt(len(vals)),B,radius,e1,e2,e3])
with open('finite_kubo_v4.csv','w') as f:
    w=csv.writer(f); w.writerow(['eta','clean','first_disorder','sample_mean','sample_SE','uniform_bound','Hoeffding_95_radius','sylvester_error','velocity_gauge_error','polarization_error']); w.writerows(rows)
print('Finite open-box:',M,'sites;',N,'orbitals; 256 Gaussian samples per eta; beta=20, sigma=.05, xi=1')
for r in rows: print('eta, clean, first, MC mean, SE, norm bound, 95% radius, independent residuals:',*r)
print('PASS: length/Sylvester/velocity gauges and exact polarization identity checked numerically')
