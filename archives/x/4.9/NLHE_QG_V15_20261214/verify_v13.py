"""V13 rational scalar checks and independent numerical diagnostics.
No external solver, no empirical material fit. The infinite-volume proof is analytic.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv,json,math,platform
import numpy as np
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent
# Recheck the inherited strong-disorder parameter condition and global EFC constant.
assert sum(F(8)**j/math.factorial(j) for j in range(17))>2000
mlo=2-F(2001,1999)**3
assert mlo>F(99,100)
s=12000
assert s*F(99,100)>108**2
# q<1/2, rho*s<1 follows from 2*pi*m>1, pi>3.
assert 6*mlo>1
Cupper=16+2*(1+F(19,s*s))
assert Cupper<20
print('RATIONAL: q<1/2, EFC prefactor <20:',float(Cupper))
# Rational robust load benchmark. With worst corner sx=2, sy=3, k=6, Ey=1,
# c=6, optimal r=sqrt(7); choose another case with rational optimum c=3.
sx,sy,k2=F(2),F(3),F(18)
c=k2/(sx*sy); assert c==3
ell=2*sx
eta=lambda l,x,y,b:l*b/((x+l)*(y*(x+l)+b))
assert eta(ell,sx,sy,k2)==F(1,3)
for x,y,b,l in product([F(1),F(3,2),F(2)],[F(2),F(3)],[F(18),F(20),F(24)],[F(0),F(1),F(4),F(10)]):
    assert eta(l,x,y,b)>=eta(l,sx,sy,k2)
# All-orders illustrative bound: sigma_min=1, sigma_x=2, K=1, M=1/10, Emax=1/2.
E=F(1,2); M=F(1,10); K=F(1); sm=F(1); sx=F(2)
B= (K+M*E)**2*E**2/(4*sx*(sm-M*E**2)); cap=B/(1+B)
assert cap==F(441,12921)
print('RATIONAL robust ideal load efficiency 1/3; all-orders example cap',cap)
# Actual V1 lattice in real-space gauge.
def box(L):
    sites=list(product(range(L),repeat=3)); n=len(sites); ix={r:i for i,r in enumerate(sites)}
    sx=np.array([[0.,1.],[1.,0.]]); sz=np.diag([1.,-1.]); H=np.kron(np.eye(n),2*sx+3*sz)
    for i,r in enumerate(sites):
        for a,T in enumerate([np.array([[0.,0.],[1.,0.]]),sz/2,-sz/2]):
            q=list(r);q[a]+=1;j=ix.get(tuple(q))
            if j is not None:H[2*i:2*i+2,2*j:2*j+2]=T;H[2*j:2*j+2,2*i:2*i+2]=T.T
    return np.array(sites),H,[np.diag(np.repeat(np.array(sites)[:,a],2)) for a in range(3)]
rng=np.random.default_rng(20261203); rows=[]; max_identity=0.; max_cocycle=0.; max_B=0.; max_real_limit=0.; max_gap=0.
# Moderate disorder deliberately used for diagnostic non-negligible signals; not a proof of its dc bulk limit.
for L in (2,3):
    sites,H0,xyz=box(L); n=len(sites); dist2=((sites[:,None]-sites[None,:])**2).sum(2)
    cov=.4**2*np.exp(-dist2/(2*.25**2)); draws=rng.multivariate_normal(np.zeros(n),cov,8)
    for draw in draws:
        H=H0+np.diag(np.repeat(draw,2)); ev,U=np.linalg.eigh(H); X,Y=[U.T@A@U for A in xyz[:2]]
        g=ev[:,None]-ev[None,:]; diag=np.eye(len(ev),dtype=bool); beta=4.;f=expit(-beta*(ev-1.4162))
        Zx=X.copy(); Zy=Y.copy();Zx[diag]=0;Zy[diag]=0
        J=-1j*g*X; dd=np.zeros_like(g);np.divide(f[:,None]-f[None,:],g,out=dd,where=~diag);Bf=dd*Zy
        delta=lambda A:1j*(Y@A-A@Y)
        dF=delta(np.diag(f))
        max_B=max(max_B,float(np.max(abs(dF+1j*g*Bf))))
        t=.37; Kt=(np.exp(1j*t*g)-1)*X; Kz=(np.exp(1j*t*g)-1)*Zx
        max_cocycle=max(max_cocycle,float(np.max(abs(Kt-Kz))))
        limit=np.trace(delta(Zx)@Bf)/n; max_real_limit=max(max_real_limit,float(abs(limit)))
        for h in [.1,.01,.001,1e-4,1e-5]:
            R=1/(h+1j*g);R2=1/(2*h+1j*g); A=J/(2*h-1j*g);r=R*dF
            direct=np.trace(J@(R2*delta(r)))/n
            weak=-np.trace(delta(A)@r)/n
            max_identity=max(max_identity,float(abs(direct-weak)))
            rows.append([L,h,float(direct.real),float(abs(direct-weak)),float(np.linalg.norm(A-Zx)/np.sqrt(n))])
assert max_identity<1e-9 and max_B<1e-12 and max_cocycle<1e-13 and max_real_limit<1e-12
with (P/'dc_identity_v13.csv').open('w') as fp:
    w=csv.writer(fp);w.writerow(['L','eta','chi','identity_abs_difference','Zx_abel_L2_error']);w.writerows(rows)
# Strong-disorder eigenfunction correlator diagnostic, finite 3^3 samples only.
sites,H0,xyz=box(3);n=len(sites); d1=abs(sites[:,None]-sites[None,:]).sum(2);d2=((sites[:,None]-sites[None,:])**2).sum(2)
cov=np.exp(-d2/(2*.25**2)); means={d:[] for d in range(7)}
for draw in s*(rng.standard_normal((24,n))@np.linalg.cholesky(cov).T):
    ev,U=np.linalg.eigh(H0+np.diag(np.repeat(draw,2))); b=np.linalg.norm(U.reshape(n,2,2*n),axis=1); Q=b@b.T
    for d in means:means[d].append(float(np.mean(Q[d1==d])))
with (P/'localization_v13.csv').open('w') as fp:
    w=csv.writer(fp);w.writerow(['distance_l1','sample_mean_EFC','analytic_upper','samples']);
    for d,vs in means.items():w.writerow([d,np.mean(vs),20*2**(-2*d/3),len(vs)])
# Gauge-linked exact single-pass reflection for finite tangential Fourier increment h.
mu=math.sqrt(2)+.002; eps=.005; N=900; q=np.linspace(-.1,.1,N,endpoint=False)+.1/N
v,w=np.meshgrid(q,q,indexing='ij'); area=(.2/N)**2/(2*np.pi)**3
m0=3-np.cos(v)-np.cos(w); t0=mu*mu-1-m0*m0; full=t0>0; v=v[full];w=w[full];t0=t0[full]
def shell(v,w):
    m=3-np.cos(v)-np.cos(w); t=mu*mu-1-m*m;k=np.pi-2*np.arcsin(np.sqrt(np.maximum(t,0)/8));aa=eps*(mu+m)
    ep=np.exp(1j*k);r=-(1+2/ep+1j*aa)/(1+2*ep+1j*aa)
    kj=m*np.sin(v)/(2*np.maximum(np.sin(k),1e-300));phik=(1+2*np.cos(k))/(5+4*np.cos(k));a_diff=2*(mu-m)/(2*mu)*phik*kj
    darg=np.imag((-2j/ep*kj+1j*eps*np.sin(v))/(1+2/ep+1j*aa)-(2j*ep*kj+1j*eps*np.sin(v))/(1+2*ep+1j*aa))
    return t,r,a_diff,a_diff-darg
_,r0,_,delta0=shell(v,w); R=abs(r0)**2
nodes,weights=leggauss(32); phase=[]
for h in [.01,.005,.002,.001,.0005,.0002]:
    vp=v+h/2; vm=v-h/2
    good=(mu*mu-1-(3-np.cos(vp)-np.cos(w))**2>0)&(mu*mu-1-(3-np.cos(vm)-np.cos(w))**2>0)
    v1,w1=v[good],w[good]; _,rp,_,_=shell(v1+h/2,w1);_,rm,_,_=shell(v1-h/2,w1)
    line=np.zeros_like(v1)
    for x,a in zip(nodes,weights):line+=a*shell(v1+h*x/2,w1)[2]*h/2
    exact=rp*np.conj(rm)*np.exp(-1j*line); shift=R[good]*np.exp(-1j*h*delta0[good])
    # Absolute integrated transfer error plus omitted first-order baseline correction.
    e1=float(area*np.sum(abs(exact-shift))); e2=float(area*np.sum(abs(R[~good]*(1-np.exp(-1j*h*delta0[~good])))))
    phase.append([h,e1,e2,e1+e2,(e1+e2)/h**1.5,int(good.sum())])
with (P/'phase_transfer_v13.csv').open('w') as fp:
    w=csv.writer(fp);w.writerow(['h','common_domain_symbol_error','omitted_grazing_difference','total_bound_diagnostic','total_over_h_1p5','grid_nodes_common']);w.writerows(phase)
# Exact probability interference law; numeric Gaussian phase characteristic comparison.
Bmat=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
for phi in np.linspace(0,2*np.pi,65):
    S=Bmat@np.diag([1,np.exp(1j*phi)])@Bmat
    assert abs(abs(S[0,0])**2-(1+np.cos(phi))/2)<1e-14
report={'exact_scalar_checks':{'q_upper':'1/2','EFC_prefactor_upper_rational':str(Cupper),'EFC_safe_prefactor':20,'robust_load_example_eta':'1/3','remainder_efficiency_example_cap':str(cap)},'numerical_only':{'max_abel_current_identity_error':max_identity,'max_cocycle_error':max_cocycle,'max_divided_difference_error':max_B,'max_TR_limit_error':max_real_limit,'finite_box_count':16,'strong_disorder_sample_count':24,'phase_transfer':phase},'environment':{'python':platform.python_version(),'numpy':np.__version__},'scope':'Analytic proof, not numerical extrapolation, establishes strong-disorder bulk DC. Finite-box data and phase quadrature are floating-point diagnostics, not certified ensemble averages or physical data.'}
(P/'certificate_v13.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
