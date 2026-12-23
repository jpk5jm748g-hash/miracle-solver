"""R05: exact-integer front checks and separate floating-point illustrations.
Run from archive root: OPENBLAS_NUM_THREADS=1 python code/r05_verify.py
"""
import itertools as it, json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; rng=np.random.default_rng(5022026)
# Exhaustive finite support states, all incident edges of Z^3 (no artificial edge deletion).
pts=list(it.product(range(3),range(2),range(2)))
dirs=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
def feature(S):
    r=max(x[0] for x in S); k=sum(x[0]==r for x in S)
    return 6*r+int(k>=2), k
nb={x:[tuple(a+b for a,b in zip(x,d)) for d in dirs] for x in pts}
mins={1:10**9,2:10**9,3:10**9}; count={1:0,2:0,3:0}; transition_count=0
for mask in range(1,1<<len(pts)):
    S={x for i,x in enumerate(pts) if mask>>i&1}; g,k=feature(S); key=min(k,3)
    edges={tuple(sorted((x,y))) for x in S for y in nb[x]}; num=0
    for x,y in edges:
        rest=S-{x,y}
        for repl,weight in [({x},1),({y},1),({x,y},3)]:
            num+=weight*(feature(rest|repl)[0]-g); transition_count+=1
    assert num>=30, (S,k,num)
    mins[key]=min(mins[key],num); count[key]+=1
# Analytic directional upper-bound minimization; mu=2 is an explicit rigorous choice.
a=lambda x: 2+1.6*np.cosh(x)
opt=minimize_scalar(lambda x:a(x)/x,bounds=(.1,4),method='bounded')
# Local-field form-factor, compare complete spectral sum and product, plus seeded MC.
max_sff=0.; mc=[]; times=np.array([.15,.4,.8,1.5]); signs=np.array(list(it.product([-1,1],repeat=10)))
for _ in range(12):
    h=rng.normal(size=10); e=signs@h
    for t in times:
        max_sff=max(max_sff,abs(abs(np.mean(np.exp(-1j*t*e)))**2-np.prod(np.cos(t*h)**2)))
for n in (4,8,12):
    h=rng.normal(size=(16000,n))
    for t in times:
        vals=np.prod(np.cos(t*h)**2,axis=1); exact=((1+np.exp(-2*t*t))/2)**n
        mc.append(dict(n=n,t=float(t),sample_mean=float(vals.mean()),analytic=float(exact),standard_error=float(vals.std(ddof=1)/np.sqrt(len(vals)))))
# Fourier propagation on a large periodic ring: negligible aliasing at sampled times, not an interval certificate.
N=4096; k=2*np.pi*np.fft.fftfreq(N); pos=np.fft.fftfreq(N)*N; moments=[]
for b in [.25,1.,2.,5.,10.,20.,40.]:
    p=np.abs(np.fft.ifft(np.exp(-2j*b*np.cos(k))))**2
    m2=float(np.sum(p*pos**2)); m4=float(np.sum(p*pos**4)); tail=float(p[np.abs(pos)>=b].sum())
    lo=b*b/(2+6*b*b)
    assert abs(m2-2*b*b)<1e-8 and abs(m4-(2*b*b+6*b**4))<1e-5 and tail+1e-10>=lo
    moments.append(dict(b=b,m2=m2,m4=m4,m2_expected=2*b*b,m4_expected=2*b*b+6*b**4,tail=tail,lower=lo))
# Staggered-field, genuinely noncommuting perturbation: 2-band Bloch wavefunction.
# Infinite-volume limit sampled by a 16384-cell periodic Fourier grid.
N2=16384; kk=2*np.pi*np.fft.fftfreq(N2); mm=np.fft.fftfreq(N2)*N2
Delta=1.; hop=.3; D=np.sqrt(Delta**2+4*hop**2*np.cos(kk/2)**2); v=-hop**2*np.sin(kk)/D; v0=hop**2/(2*np.sqrt(Delta**2+4*hop**2))
wplus=(1+Delta/D)/2; wminus=1-wplus; stagger=[]
for t in [50.,200.,800.,3200.]:
    psi=np.stack([np.cos(D*t)-1j*np.sin(D*t)*Delta/D,-1j*np.sin(D*t)*hop*(1+np.exp(1j*kk))/D]); p=np.sum(np.abs(np.fft.ifft(psi,axis=1))**2,axis=0)
    char_num=np.sum(p*np.exp(1j*mm/t)); char_limit=np.mean(wplus*np.exp(1j*v)+wminus*np.exp(-1j*v)); tail=float(p[np.abs(mm)>v0*t].sum())
    assert abs(p.sum()-1)<1e-12
    stagger.append(dict(t=t,tail=tail,velocity_threshold=v0,characteristic_error=float(abs(char_num-char_limit)),normalization_residual=float(abs(p.sum()-1))))
# Lattice shell counts in Z^d (positive radius): choose nonzero coords and compositions.
def shells(d,r):
    return sum(math.comb(d,k)*2**k*math.comb(r-1,k-1) for k in range(1,min(d,r)+1)) if r else 1
rs=np.arange(1,201); sh=np.array([shells(3,int(r)) for r in rs]); decay=np.exp(-rs)
# Explicit tail bound beyond 200 for xi=1 using shell <= 4(r+1)^2+2 (exact formula 4r^2+2).
# sum_{j>=1} (201+j)^2 exp(-j) computed by geometric series.
z=math.exp(-1); tailcoef=math.exp(-200)*(4*(201**2*z/(1-z)+402*z/(1-z)**2+z*(1+z)/(1-z)**3)+2*z/(1-z))
ts=np.logspace(-2,5,150); S=np.array([1+np.sum(sh*np.where(2*t*decay<=1,t*decay,1-1/(4*t*decay)))+t*tailcoef for t in ts]); jsum=float(np.sum(sh*decay)+tailcoef)
old=np.minimum(2,2e-5*ts*(1+jsum*ts)); new=np.minimum(2,2e-5*ts*S)
assert np.all(new <= old+1e-12) # exact integral bound is never larger than the quadratic bound.
# finite-window Schwarz-Pick: f=tanh(kappa*(z-shift)), exact full-strip extremal illustration, no physical correlator claimed.
kappa=1.; rect=[]
for t in np.linspace(-1.8,1.8,37):
    f=np.tanh(t-.3); df=1-f*f; rr=np.tanh(2-abs(t)); assert df<= (1-f*f)/rr+1e-13
    rect.append(dict(t=float(t),r=float(rr),ratio=float(df*rr/(1-f*f))))
# One-qubit arbitrary-unitary net for a fixed encoded rotation; objective |Tr(V U)|^2/4.
H=np.array([[.31,.37+.21j],[.37-.21j,-.58]]); U=expm(1j*H); net=[]
for m in (1,2,3,4,8,12):
    grid=np.linspace(-np.pi,np.pi,2*m+1); best=-1.; witness=None
    # Vectorize Pauli exponential for Hermitian matrices in batches, avoiding thousands of SciPy calls.
    aa,dd,rr,ii=np.meshgrid(grid,grid,grid,grid,indexing='ij'); aa=aa.ravel();dd=dd.ravel();rr=rr.ravel();ii=ii.ravel()
    c=(aa+dd)/2; z=(aa-dd)/2; radius=np.sqrt(z*z+rr*rr+ii*ii); phase=np.exp(1j*c); sinc=np.sinc(radius/np.pi); co=np.cos(radius)
    tr=phase*((co+1j*sinc*z)*U[0,0]+(co-1j*sinc*z)*U[1,1]+(1j*sinc*(rr+1j*ii))*U[1,0]+(1j*sinc*(rr-1j*ii))*U[0,1])
    val=abs(tr)**2/4; j=int(np.argmax(val)); best=float(val[j]); err=np.pi*2/m; assert best<=1+1e-12 and best+err>=1-1e-12
    witness=[float(aa[j]),float(dd[j]),float(rr[j]),float(ii[j])]; net.append(dict(m=m,count=len(val),max_fidelity=best,error_bound=err,log_coordinates=witness))
# Exact 2-site formula cross-check via channel Choi states, using explicit density evolution.
X=np.array([[0,1],[1,0]],complex); I=np.eye(2); phi=np.array([1,0,0,1])/np.sqrt(2); P=np.outer(phi,phi); bench=[]
for theta in np.linspace(0,np.pi/4,17):
    U2=expm(-1j*theta*np.kron(X,X)); W=np.kron(I,U2); rho=W@np.kron(P,I/2)@W.conj().T
    reduced=np.trace(rho.reshape(4,2,4,2),axis1=1,axis2=3); fe=float(np.trace(P@reduced).real)
    assert abs(fe-np.cos(theta)**2)<1e-12
    bench.append(dict(theta=float(theta),fidelity=fe,analytic=float(np.cos(theta)**2)))
fig,ax=plt.subplots(1,2,figsize=(9,3.5),constrained_layout=True)
ax[0].plot([.6,6*np.e],[0,0],lw=7,color='#8b9aa8',solid_capstyle='butt',label='R04');ax[0].plot([1, a(1.6)/1.6],[1,1],lw=7,color='#176d7a',solid_capstyle='butt',label='R05 (explicit $\\mu=8/5$)');ax[0].scatter([.6,6*np.e,1,a(1.6)/1.6],[0,0,1,1],s=22,color='#172f40');ax[0].set_yticks([0,1],['R04','R05']);ax[0].set_xlim(0,17.5);ax[0].set_xlabel('Directional ray speed / $\\gamma$');ax[0].set_title('Proved lower and upper thresholds');ax[0].grid(axis='x',alpha=.2)
ax[1].loglog(ts,old,label='R03 quadratic',color='#8996a5');ax[1].loglog(ts,new,label='R05 log-volume',color='#176d7a');ax[1].set_xlabel('$J_0 t/\\hbar$');ax[1].set_ylabel('Upper bound on norm error');ax[1].set_title('Perturbation estimate');ax[1].legend(frameon=False);ax[1].grid(alpha=.2)
fig.savefig(ROOT/'figures/r05_bounds.pdf');plt.close(fig)
res=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),exact_front=dict(states=sum(count.values()),transitions=transition_count,counts=count,min_drift_numerators_over_30=mins),directional=dict(explicit_upper=float(a(1.6)/1.6),optimized_upper_numeric=float(opt.fun),mu_numeric=float(opt.x)),sff_max_residual=float(max_sff),sff_monte_carlo=mc,ballistic_moments=moments,staggered=stagger,lattice_tail_bound_coefficient=tailcoef,finite_rectangle=rect,gate_net=net,two_site=bench)
(ROOT/'data/r05_results.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k not in ('sff_monte_carlo','finite_rectangle','two_site')},indent=2))
