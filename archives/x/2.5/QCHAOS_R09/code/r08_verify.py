"""R08 exact rational certificates and independent floating-point checks.
Run from archive root: OPENBLAS_NUM_THREADS=1 python code/r08_verify.py
No specialized external solver required."""
from fractions import Fraction as F
from math import isqrt, log, sqrt, cosh, sinh, ceil, pi
from pathlib import Path
import itertools as it, json, platform, time
import numpy as np
import scipy
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; data=root/'data'; figs=root/'figures'; start=time.time()
def boundary(k):
    z=isqrt(4*k);return 2*(z+(z*z!=4*k))
def frontier(m):
    C=[(F(0),F(0)),(F(5,12),-F(1,4))]
    for k in range(2,m):
        b=boundary(k); s=k-F(b,5); r=F(3*b,5); u=F(4*k,5); a,z=C[-1];ap,zp=C[-2]
        C.append((a+(1+(u+s)*a-s*ap)/r,z+(-u+(u+s)*z-s*zp)/r))
    a,z=C[-1];ap,zp=C[-2];s=m-F(boundary(m),5);u=F(4*m,5)
    v=(u-(u+s)*z+s*zp)/(1+(u+s)*a-s*ap);g=[a*v+z for a,z in C]
    assert g[0]==0 and all(x<=y for x,y in zip(g,g[1:])) and g[-1]<1
    assert F(3,5)+F(12,5)*g[1]==v
    for k in range(2,m+1):
        b=boundary(k); s=k-F(b,5); u=F(4*k,5); r=F(3*b,5)
        assert u*(1-g[k-1])-s*(g[k-1]-g[k-2])+r*(g[min(k,m-1)]-g[k-1])==v
    assert F(4*(m+1),5)*(1-g[-1])>=v
    return v,g
front=[]
for m in range(2,25):
    v,g=frontier(m);front.append(dict(m=m,v=str(v),decimal=float(v),g=[str(x) for x in g]))
assert v>F(140374753,100000000)
q=F(211,50); c=F(12,125); a=2+F(4,5)*(q+1/q); b=F(3,5)*(10+q+1/q); rho=a-c*b
assert 0<c<F(1,6) and c*(a+F(18,5))-b*c*c<=F(4,5)
loglb=2*sum(((q-1)/(q+1))**(2*j+1)/F(2*j+1) for j in range(50))
assert rho/loglb<F(328708,100000)
print('frontier',float(v),'upper',float(rho)/log(float(q)),flush=True)
# Exact drift on a 3x2x2 box, including ALL outward edges.
from math import lcm
pts=list(it.product(range(3),range(2),range(2))); dirs=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
def nb(x):return [tuple(a+b for a,b in zip(x,d)) for d in dirs]
N={x:nb(x) for x in set(pts)|{y for x in pts for y in nb(x)}}
den=lcm(v.denominator,*(x.denominator for x in g));gi=[int(x*den) for x in g];vi=int(v*den)
def G(S):
    r=max(x[0] for x in S);k=sum(x[0]==r for x in S);return den*r+gi[min(k,len(gi))-1]
# integer weights for q=211/50, x in [-1,3]
w={x:211**(x[0]+1)*50**(3-x[0]) for x in N}
# F=M-cP, scale by 125
def Q(S):return sum(w[x]*(125-12*sum(y in S for y in N[x])) for x in S)
count=0;minslack=None
for mask in range(1,1<<len(pts)):
    S={x for i,x in enumerate(pts) if mask>>i&1};g0=G(S);q0=Q(S);dg=dq=0
    for x,y in {tuple(sorted((x,y))) for x in S for y in N[x]}:
        base=S-{x,y}
        for B,p in [({x},1),({y},1),({x,y},3)]:
            T=base|B;dg+=p*(G(T)-g0);dq+=p*(Q(T)-q0);count+=1
    assert dg>=5*vi and dq*rho.denominator<=5*rho.numerator*q0
    ss=F(dg,5*den)-v; minslack=ss if minslack is None else min(minslack,ss)
print('exact frontier configurations',2**len(pts)-1,'transitions',count,flush=True)
# Spatial transfer in the self-dual kicked Ising chain, uniform quenched phases.
def rank_exact(M):
    A=[[F(int(x)) for x in row] for row in M];rank=0
    for j in range(len(A[0])):
        k=next((k for k in range(rank,len(A)) if A[k][j]),None)
        if k is None:continue
        A[rank],A[k]=A[k],A[rank];p=A[rank][j];A[rank]=[x/p for x in A[rank]]
        for k in range(rank+1,len(A)):
            z=A[k][j]
            if z:A[k]=[x-z*y for x,y in zip(A[k],A[rank])]
        rank+=1
        if rank==len(A):break
    return rank
def shift(s,t,k,rev):
    return sum(((s>>j)&1)<<((( -j if rev else j)+k)%t) for j in range(t))
transfer=[];raw={}
for t in range(1,6):
    d=1<<t; pairs=[(i,j) for i in range(d) for j in range(d) if i.bit_count()==j.bit_count()];r=len(pairs)
    # Integer complex numerator V0, global phase omitted.
    flips=lambda s:(s^(((s<<1)&(d-1))|(s>>(t-1)))).bit_count()
    V=np.array([[1j**((x^s).bit_count())*(-1j)**flips(s) for s in range(d)] for x in range(d)],dtype=complex)
    A=np.array([[V[i,k]*V[j,l].conjugate() for k,l in pairs] for i,j in pairs]);Ar=A.real.astype(np.int64);Ai=A.imag.astype(np.int64)
    # Verify invariant dihedral permutation vectors exactly.
    D=np.array([[int(i==shift(j,t,k,rev)) for i,j in pairs] for rev in [False,True] for k in range(t)],dtype=np.int64).T
    assert np.array_equal(Ar@D,d*D) and not np.any(Ai@D)
    h=rank_exact(D.T@D)
    R=Ar.copy();I=Ai.copy();m=1;cert=None
    # Every intermediate integer dot sum is <= 2*r*d^(m-1), since each entry of a contraction has modulus <=1.
    while True:
        norm2=sum(int(x)**2 for x in R.flat)+sum(int(x)**2 for x in I.flat)
        delta=F(norm2,d**(2*m))-h
        assert delta>=0
        if delta<1:cert=delta;break
        if 2*r*d**m>=2**63:break
        R,I=R@Ar-I@Ai,R@Ai+I@Ar;m+=1
    assert cert is not None,(t,m,float(delta))
    raw[f'transfer_t{t}_real']=Ar;raw[f'transfer_t{t}_imag']=Ai;raw[f'transfer_t{t}_fixed']=D
    raw[f'transfer_t{t}_power_real']=R;raw[f'transfer_t{t}_power_imag']=I
    # Floating trace comparison, not used in exact convergence proof.
    S=A/d; vals=[float(np.trace(np.linalg.matrix_power(S,L)).real) for L in [2,4,8,16,32]]
    transfer.append(dict(t=t,rank=r,limit=h,m=m,delta=str(cert),delta_decimal=float(cert),traces=vals));print('transfer',t,r,h,m,float(cert),flush=True)
# Independent direct contraction check on random finite L x t kicked Ising traces.
rng=np.random.default_rng(81312); direct=[]
def vv(h,t):
    d=1<<t
    return np.array([[1j**((i^j).bit_count())*(-1j)**(j^(((j<<1)&(d-1))|(j>>(t-1)))).bit_count()*np.exp(-1j*h*(t-2*j.bit_count()))/np.sqrt(d) for j in range(d)] for i in range(d)])
for L in range(2,6):
    d=1<<L; K=np.array([[(-1j)**((i^j).bit_count())/np.sqrt(d) for j in range(d)] for i in range(d)])
    zs=np.array([[1-2*((j>>k)&1) for k in range(L)] for j in range(d)])
    for t in range(1,6):
        hs=rng.uniform(-pi,pi,L);phase=np.exp(-1j*(pi/4*np.sum(zs*np.roll(zs,1,axis=1),axis=1)+zs@hs));U=K*phase
        P=np.eye(1<<t,dtype=complex)
        for h0 in hs:P=P@vv(h0,t)
        left=np.trace(np.linalg.matrix_power(U,t));right=np.exp(-1j*pi*L*t/4)*np.trace(P)
        e=abs(left-right);assert e<2e-12;direct.append(dict(L=L,t=t,h=hs.tolist(),error=float(e)))
# Strictly finite-range controlled-cut quantum chain; include control-flipping probes.
I2=np.eye(2);X=np.array([[0,1],[1,0.]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.])
def embed(P,i,n):
    a=np.array([[1.]])
    for k in range(n):a=np.kron(a,P if k==i else I2)
    return a
n=5; dim=1<<n;ops=[[embed(P,i,n) for i in range(n)] for P in [X,Y,Z]];x,y,z=ops
J=.65;K=.35;g=.15; B=[J*(x[i]@x[i+1]+y[i]@y[i+1])+K*z[i]@z[i+1] for i in range(n-1)]; Hbase=sum((.2+.1*i)*z[i]+.23*x[i] for i in range(n)); Es=[];Vs=[];Hs=[]
for s in range(dim):
    H=Hbase+sum(B[i] for i in range(n-1) if s>>i&1)+g*(2*s.bit_count()-n)*np.eye(dim);e,V=eigh(H);Es.append(e);Vs.append(V);Hs.append(H)
Es=np.array(Es);Vs=np.array(Vs);Hs=np.array(Hs);raw['fragment_H']=Hs;raw['fragment_E']=Es;raw['fragment_V']=Vs
# probes X_control(0) X_dynamic(0), X_control(n-1) Y_dynamic(n-1)
A=x[0];Bprobe=y[-1]; mA=1;mB=1<<(n-1);gap=sum(1<<i for i in range(1,n-1));good=np.array([(s&gap)!=gap for s in range(dim)]); Delta=2*abs(g)+max(np.linalg.norm(b,2) for b in B)
frag=[];maxgood=0
for t in [0,.3,1.,3.,10.,50.]:
    U=np.array([(V*np.exp(-1j*t*e))@V.conj().T for V,e in zip(Vs,Es)]);At=np.array([U[s^mA].conj().T@A@U[s] for s in range(dim)])
    C=np.array([At[s^mB]@Bprobe-Bprobe@At[s] for s in range(dim)]);maxgood=max(maxgood,float(np.max(np.linalg.norm(C[good],axis=(1,2)))))
    raw[f'fragment_comm_t{t}']=C
    for beta in [0,.5,2.,5.]:
        wt=np.exp(-beta*(Es-Es.min()));Ztot=wt.sum(); probs=wt.sum(axis=1)/Ztot; cc=0.
        for s in range(dim):
            cv=C[s]@Vs[s];cc+=np.sum(wt[s]*np.sum(abs(cv)**2,axis=0))/Ztot
        p=1/(1+np.exp(-beta*Delta));bad=probs[~good].sum();bound=4*p**(n-2)
        assert bad<=p**(n-2)+1e-12 and cc<=4*bad+1e-11
        frag.append(dict(t=t,beta=beta,C=float(cc),bad_probability=float(bad),bound=float(bound)))
assert maxgood<1e-10
# Operational recovery from the center data qubit with 3 cells retained.
recover=[]; keep=[1,2,3]; omit=[0,4]; dR=2**len(keep); dO=2**len(omit)
def reduce_data(A):
    order=keep+omit
    return np.trace(A.reshape([2]*(2*n)).transpose(order+[i+n for i in order]).reshape(dR,dO,dR,dO),axis1=1,axis2=3)/dO
for t in [0,.3,1.,3.,10.,50.]:
    U=np.array([(V*np.exp(-1j*t*e))@V.conj().T for V,e in zip(Vs,Es)]);weights=[]
    for P in [x[2],y[2],z[2]]:
        blocks=[]
        for k in range(1<<len(keep)):
            vals=[reduce_data(U[s].conj().T@P@U[s]) for s in range(dim) if sum(((s>>j)&1)<<i for i,j in enumerate(keep))==k]
            blocks.append(sum(vals)/len(vals))
        W=float(np.mean([np.trace(b@b).real/dR for b in blocks]));assert W>=.25-1e-12
        weights.append(W)
    recover.append(dict(t=t,weights=weights,decoder_Fe=(1+sum(weights))/4,lower=.4375))
# MSS two-level obstruction: maximum derivative/deficiency ratio for frequency x is x/sinh(x).
xs=np.geomspace(1e-3,20,200); maxerr=0
for xx in xs:
    s=1/cosh(xx);theta=np.arccos(s);lhs=xx*s*np.sin(theta);rhs=1-s*np.cos(theta);target=xx/sinh(xx);maxerr=max(maxerr,abs(lhs/rhs-target));assert lhs<=rhs+1e-13
print('fragment max good norm',maxgood,'transfer max direct residual',max(x['error'] for x in direct),'MSS ratio max residual',maxerr,flush=True)
fig,ax=plt.subplots(figsize=(6.8,3.6)); ax.plot([f['m'] for f in front],[f['decimal'] for f in front],marker='o',ms=2,label='R08 exact lower');ax.axhline(1.2699637848886758,ls='--',label='R07 lower');ax.axhline(float(rho)/log(float(q)),ls='-.',label='R08 upper');ax.set(xlabel='Frontier cutoff m',ylabel='Speed / gamma');ax.legend();fig.tight_layout();fig.savefig(figs/'r08_speed.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.8,3.6));
for be in [0,.5,2.,5.]:
    rows=[z for z in frag if z['beta']==be];ax.plot([z['t'] for z in rows],[z['C'] for z in rows],marker='o',label=f'beta={be:g}');ax.axhline(rows[0]['bound'],lw=.7,ls=':')
ax.set(xlabel='Time (hbar=1)',ylabel='Thermal squared commutator');ax.legend();fig.tight_layout();fig.savefig(figs/'r08_fragment.pdf');plt.close(fig)
np.savez_compressed(data/'r08_raw.npz',**raw)
result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),frontier=front,upper=dict(q=str(q),c=str(c),rho=str(rho),log_lower=str(loglb),bound=float(rho)/log(float(q))),checks=dict(configurations=2**len(pts)-1,marked_transitions=count,min_frontier_slack=str(minslack)),transfer=transfer,direct_transfer=direct,fragmentation=frag,recovery=recover,fragment_max_good=maxgood,fragment_delta=float(Delta),mss_ratio_residual=maxerr,elapsed=time.time()-start)
(data/'r08_results.json').write_text(json.dumps(result,indent=2));print('PASS',time.time()-start,flush=True)
