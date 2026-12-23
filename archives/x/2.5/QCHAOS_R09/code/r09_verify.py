"""R09: exact frontier and dyadic transfer certificates; separate numeric checks.
Run from anywhere: OPENBLAS_NUM_THREADS=2 python code/r09_verify.py
"""
from fractions import Fraction as F
from math import isqrt, lcm, log, exp, tanh, pi
import itertools as it, json, platform, time
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; data=root/'data'; figs=root/'figures'; start=time.time()
old=json.loads((data/'r08_results.json').read_text()); row=old['frontier'][-1]; v=F(row['v']); g=list(map(F,row['g'])); m=len(g)
# Recheck R08 certificate independently before using it.
def b(k):
    t=isqrt(4*k); return 2*(t+(t*t<4*k))
assert g[0]==0 and all(x<=y for x,y in zip(g,g[1:])) and g[-1]<1
assert F(3,5)+F(12,5)*g[1]==v
for k in range(2,m+1):
    assert F(4*k,5)*(1-g[k-1])-(k-F(b(k),5))*(g[k-1]-g[k-2])+F(3*b(k),5)*(g[min(k,m-1)]-g[k-1])==v
assert F(4*(m+1),5)*(1-g[-1])>=v
front=[]
for z in [F(101,100),F(21,20),F(11,10),F(6,5),F(5,4),F(3,2),F(2)]:
    delta=1-1/z; h=[1-delta*x for x in g]; alpha=delta*(v-(z-1)/5)
    assert alpha>0 and 1/z<h[-1]<=1
    assert F(4,5)*(1/z-1)+F(1,5)*(z-1)+F(12,5)*(h[1]-1)==-alpha
    for k in range(2,m+2):
        a=h[min(k,m)-1]; prev=h[min(k-1,m)-1]; nxt=h[min(k+1,m)-1]
        drift=F(4*k,5)*(1/z-a)+(k-F(b(k),5))*(prev-a)+F(3*b(k),5)*(nxt-a)
        assert drift<=-alpha*a
    front.append(dict(z=str(z),alpha=str(alpha),h_min=str(h[-1]),speed_threshold=float(alpha)/log(float(z))))
print('frontier tilted exact certificates:',len(front), 'thresholds', [x['speed_threshold'] for x in front],flush=True)
# Transfer t=6: numerical search proposes extra exact integer vectors.
def rank_exact(M):
    a=[[F(int(x)) for x in row] for row in M]; q=0
    for j in range(len(a[0])):
        k=next((k for k in range(q,len(a)) if a[k][j]),None)
        if k is None:continue
        a[k],a[q]=a[q],a[k]; z=a[q][j];a[q]=[x/z for x in a[q]]
        for k in range(q+1,len(a)):
            z=a[k][j]
            if z:a[k]=[x-z*y for x,y in zip(a[k],a[q])]
        q+=1
        if q==len(a):break
    return q
t=6; d=1<<t; pairs=np.array([(i,j) for i in range(d) for j in range(d) if i.bit_count()==j.bit_count()]); r=len(pairs); p,s=pairs.T
flips=lambda x:(x^(((x<<1)&(d-1))|(x>>(t-1)))).bit_count()
V=np.array([[1j**((i^j).bit_count())*(-1j)**flips(j) for j in range(d)] for i in range(d)])
Ac=V[p[:,None],p[None,:]]*V[s[:,None],s[None,:]].conj();assert not np.any(Ac.imag);A=Ac.real.astype(np.int64); Af=A.astype(float); S=Af/d
D=np.array([[int(i==sum(((j>>b)&1)<<(((-b if rev else b)+k)%t) for b in range(t))) for i,j in pairs] for rev in [False,True] for k in range(t)]).T.astype(np.int64)
assert rank_exact(D.T@D)==12 and np.array_equal(A@D,d*D)
Q=np.linalg.qr(D)[0]; e,U=eigh((S+S.T)/2,subset_by_index=[r-13,r-1]); P=U@U.T-Q@Q.T
j=int(np.argmax(P.diagonal())); z=P[:,j]/P[j,j]; fr=[F(float(x)).limit_denominator(1000) for x in z]; den=lcm(*(x.denominator for x in fr)); plus=np.array([int(x*den) for x in fr],dtype=np.int64)
# All products below have simple integer bounds below int64.
assert np.max(abs(plus))<1000 and np.any(plus) and not np.any(D.T@plus) and np.array_equal(A@plus,d*plus)
e,U=eigh((S+S.T)/2,subset_by_index=[0,1]); P=U@U.T; W=np.rint(96*P).astype(np.int64); j=int(np.argmax(P.diagonal())); x=W[:,j]; k=next(k for k in range(r) if np.any(W[:,k]) and not np.array_equal(W[:,k],x) and not np.array_equal(W[:,k],-x)); minus=W[:,[j,k]]
assert np.max(abs(minus))<=1 and rank_exact(minus.T@minus)==2 and np.array_equal(A@minus,-d*minus)
Bplus=np.column_stack((D,plus)); assert rank_exact(Bplus.T@Bplus)==13 and not np.any(Bplus.T@minus)
# Exact dyadic rounded powers. Binary64 matmul is exact for integer products/sums under explicit bound.
# Independent integer direct multiplication for selected entries is an extra sanity check.
scale=1<<32; B=np.eye(r,dtype=np.int64)*scale; certs=[]; rng=np.random.default_rng(91409)
for m0 in range(1,31):
    maxval=int(np.max(np.abs(B))); assert r*maxval < 2**53 and maxval*d < 2**63
    Cfloat=B.astype(float)@Af; assert np.all(np.isfinite(Cfloat)) and np.all(Cfloat==np.rint(Cfloat)); C=Cfloat.astype(np.int64)
    for i,j in rng.integers(0,r,(20,2)):
        assert int(C[i,j])==sum(int(a)*int(b) for a,b in zip(B[i],A[:,j]))
    B=(C+d//2)//d
    n2=sum(int(a)**2 for a in B.flat); n=isqrt(n2); n+=(n*n!=n2)
    err=F(m0*r,2*scale); delta=(F(n,scale)+err)**2-15
    certs.append(dict(m=m0,norm_squared_integer=str(n2),norm_upper_numerator=str(n),error=str(err),delta_upper=str(delta),delta_decimal=float(delta)))
    if delta<F(1,4):break
assert delta<F(1,4) and m0<=30
print('t6 exact peripheral dimensions',13,2,'dyadic m',m0,'delta upper',float(delta),flush=True)
# General phase law: full transfer matrix and independently computed finite traces.
# S0 contraction bound on complement uses n=m+1; h=15.
raw={'t6_pairs':pairs,'t6_A':A.astype(np.int8),'t6_plus':Bplus,'t6_minus':minus,'t6_rounded_power':B}
nonuniform=[]
for tt in range(1,7):
    dd=1<<tt; mags=np.array([tt-2*i.bit_count() for i in range(dd)]); diff=(mags[:,None]-mags[None,:]).reshape(-1)
    VV=np.array([[1j**((i^j).bit_count())*(-1j)**(j^(((j<<1)&(dd-1))|(j>>(tt-1)))).bit_count() for j in range(dd)] for i in range(dd)])/np.sqrt(dd)
    WW=np.kron(VV,VV.conj());
    # Full matrix for t6 is 4096x4096; avoid dense powers for that case; use a direct trace at L=2.
    for sigma in [.25,.75,1.5]:
        eta=exp(-2*sigma*sigma); ch=np.exp(-.5*sigma*sigma*diff**2); TT=WW*ch
        if tt==6:
            trace2=float(np.einsum('ij,ji->',TT,TT).real); vals=[trace2]
        else:
            vals=[float(np.trace(np.linalg.matrix_power(TT,L)).real) for L in [2,4,8]]
        nonuniform.append(dict(t=tt,sigma=sigma,eta=eta,L=[2] if tt==6 else [2,4,8],values=vals))
    del WW,TT
# MSS rigidity: exact rational real-axis Schwarz map examples h(w)=(r+c w)/(1+r c w).
checks=0
for r0 in [F(1,2),F(9,10),F(99,100),F(999,1000)]:
    for a0 in [F(0),F(1,2),F(99,100)]:
        for w in [F(i,20) for i in range(-18,19)]:
            for c0 in [F(-1),F(-1,2),F(0),F(1,2),F(1)]:
                f=w*(r0+c0*w)/(1+r0*c0*w); ss=abs(w)
                err=ss*(1-r0)*(1+ss)/(1-r0*ss)
                assert abs(f-w)<=err
                ratio=(1+f)/(1-a0*f); target=(1+w)/(1-w)
                assert abs(ratio-target)<=2*err/(1-ss)**2+(1-a0)*ss*(1+ss)/(1-ss)**2
                checks+=1
print('MSS rational checks',checks,flush=True)
# Constructive controlled-cut decoder simulation with Gibbs gauge and arbitrary control-flip perturbations.
I=np.eye(2); X=np.array([[0,1],[1,0.]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.])
def emb(p,i,n):
    a=np.array([[1.]])
    for k in range(n):a=np.kron(a,p if k==i else I)
    return a
# 4 cells, logical at cell 1, retain cells 0,1,2. cuts at left 0, right 1 or 2.
# asymmetric search lengths l=1 and r=2; exact physical channel via full 8-qubit unitary.
n=4; N=2*n; dim=1<<N; zc=[emb(Z,2*j,N) for j in range(n)]; xd=[emb(X,2*j+1,N) for j in range(n)]; yd=[emb(Y,2*j+1,N) for j in range(n)]; zd=[emb(Z,2*j+1,N) for j in range(n)]; xc=[emb(X,2*j,N) for j in range(n)]
H=sum(.17*zc[j]+(.23+.05*j)*zd[j]+.29*xd[j] for j in range(n)); bonds=[]
for j in range(n-1):
    bond=.41*(xd[j]@xd[j+1]+yd[j]@yd[j+1])+.31*zd[j]@zd[j+1]; bonds.append(bond);H=H+(np.eye(dim)+zc[j])@bond/2
P=sum(xc); eps=.04; logical=3; gauge=[k for k in range(N) if k!=logical]; perm=[logical]+gauge; inv=np.argsort(perm); dg=dim//2
# exact Bell plus reference, trace out original logical from Gibbs state then reset to Bell.
def partial(M,keep,nq):
    omit=[i for i in range(nq) if i not in keep]; b=1<<len(keep); c=1<<len(omit); order=keep+omit
    return np.trace(M.reshape([2]*(2*nq)).transpose(order+[i+nq for i in order]).reshape(b,c,b,c),axis1=1,axis2=3)
def full_order(M,order):
    n=len(order); perm=np.argsort(order).tolist(); return M.reshape([2]*(2*n)).transpose(perm+[i+n for i in perm]).reshape(1<<n,1<<n)
# State order reference then physical qubits; logical index in physical +1.
e,VV=eigh(H); ep,Vp=eigh(H+eps*P); results=[]; maxherald=0.; maxviolation=0.; beta_list=[0.,.5,1.5]
# decoder: measure retained controls (0,2,4); conditioned on a closed left and a closed right,
# invert local data Hamiltonian on cells 1..rightcut. Other branch output I/2.
ret=[0,1,2,3,4,5]; retained=[0]+[i+1 for i in ret]; dRet=1<<len(ret)
ctrl=[0,2,4]; branches=[]
for bits in it.product([0,1],repeat=3):
    # bit 1 is Z=-1 and cut closed.
    good=bits[0]==1 and (bits[1]==1 or bits[2]==1); R=1 if bits[1]==1 else 2
    idx=np.array([a for a in range(dRet) if all(((a>>(len(ret)-1-q))&1)==bit for q,bit in zip(ctrl,bits))]);
    # two or one data spins (cells 1..R). Decoder Udag embedded in retained 6 qubits.
    if good:
        # local data H only, all included interior bonds open; embedding in retained six-qubit algebra.
        DDx=[emb(X,2*j+1,6) for j in range(3)]; DDy=[emb(Y,2*j+1,6) for j in range(3)]; DDz=[emb(Z,2*j+1,6) for j in range(3)]
        Hl=sum((.23+.05*j)*DDz[j]+.29*DDx[j] for j in range(1,R+1))
        for j in range(1,R):Hl=Hl+.41*(DDx[j]@DDx[j+1]+DDy[j]@DDy[j+1])+.31*DDz[j]@DDz[j+1]
        el,Ul=eigh(Hl)
    else:el=Ul=None
    branches.append((bits,good,idx,el,Ul))
phi=np.array([1,0,0,1])/np.sqrt(2); Phi=np.outer(phi,phi)
for beta in beta_list:
    w=np.exp(-beta*(e-e.min())); rho=(VV*(w/w.sum()))@VV.conj().T; gauge_rho=partial(rho,gauge,N); rho0=full_order(np.kron(Phi,gauge_rho),[0,logical+1]+[k+1 for k in gauge]);
    prob_good=0.; avg_len=0.
    diag=rho.diagonal().real
    for bits,good,idx,_,_ in branches:
        if not good:continue
        prob=sum(diag[a] for a in range(dim) if all(((a>>(N-1-q))&1)==bit for q,bit in zip(ctrl,bits))); prob_good+=prob; avg_len+=prob*(2 if bits[1]==1 else 3)
    for t0 in [0.,.5,2.,5.]:
        for perturb,ee,UU in [(0.,e,VV),(eps,ep,Vp)]:
            U=(UU*np.exp(-1j*t0*ee))@UU.conj().T; big=np.kron(I,U); rr=partial(big@rho0@big.conj().T,retained,N+1); fe=0.; success=0.; goodfe=0.
            for bits,good,idx,el,Ul in branches:
                idx2=np.concatenate((idx,idx+dRet)); a=np.zeros_like(rr); a[np.ix_(idx2,idx2)]=rr[np.ix_(idx2,idx2)]; pr=float(np.trace(a).real)
                if good:
                    dec=(Ul*np.exp(1j*t0*el))@Ul.conj().T; Dd=np.kron(I,dec); b=partial(Dd@a@Dd.conj().T,[0,logical+1],7); f=float(np.trace(Phi@b).real); success+=pr; goodfe+=f;fe+=f
                else:fe+=pr/4
            if perturb==0.:
                maxherald=max(maxherald,abs(goodfe-prob_good),abs(success-prob_good),abs(fe-(.25+.75*prob_good)))
            else:
                maxviolation=max(maxviolation,prob_good-perturb*t0*avg_len-fe)
            results.append(dict(beta=beta,t=t0,epsilon=perturb,p_good_initial=float(prob_good),avg_good_length=float(avg_len),success=float(success),good_Fe=float(goodfe),Fe=float(fe),bound=float(.25+.75*prob_good if perturb==0 else max(0,prob_good-perturb*t0*avg_len))))
assert maxherald<1e-10 and maxviolation<1e-10
raw.update(fragment_H=H,fragment_P=P,fragment_e=e,fragment_ep=ep)
print('decoder',len(results),'max ideal residual',maxherald,'perturbation bound violation',maxviolation,flush=True)
# Data/figures
out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),frontier=front,t6=dict(d=d,r=r,positive_dim=13,negative_dim=2,scale=scale,certificates=certs,chosen_m=m0,delta_upper=str(delta),delta_decimal=float(delta)),nonuniform=nonuniform,mss_rational_checks=checks,decoder=results,max_ideal_residual=maxherald,max_perturbation_violation=maxviolation,seconds=time.time()-start)
(data/'r09_results.json').write_text(json.dumps(out,indent=2));np.savez_compressed(data/'r09_raw.npz',**raw)
fig,ax=plt.subplots(figsize=(6.5,3.2)); ts=np.linspace(0,25,201)
for speed in [.5,1.,1.2,1.35]:
    yy=np.ones_like(ts)
    for rec in front:
        z=float(F(rec['z'])); a=float(F(rec['alpha'])); h=float(F(rec['h_min'])); yy=np.minimum(yy,np.exp((speed*log(z)-a)*ts)/h)
    ax.semilogy(ts,yy,label=f'a/gamma={speed}')
ax.set(xlabel='dimensionless time gamma t',ylabel='certified probability upper bound',ylim=(1e-5,1.1));ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(figs/'r09_tail.pdf');plt.close(fig)
print('PASS',time.time()-start,flush=True)
