"""Independent finite spin checks of R19 (floating point, not a proof of exact Bohr separation)."""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, eigvalsh
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply
J=1.; g=math.pi; beta=.4; gamma=.19; tol=2e-8

def ep(k): return 2*np.sqrt(g*g+J*J-2*g*J*np.cos(k))
def rr(k): return (g-J*np.cos(k))/np.sqrt(g*g+J*J-2*g*J*np.cos(k))
def grid(n,sec): return 2*np.pi*(np.arange(n)+(0.5 if sec==0 else 0.))/n

def spin(n):
    d=2**n; H=np.zeros((d,d)); X=[]; Z=[]; par=np.array([(-1)**s.bit_count() for s in range(d)])
    idx=np.arange(d)
    for j in range(n):
        z=1-2*((idx>>j)&1); H[idx,idx]-=g*z
        x=np.zeros((d,d)); x[idx^(1<<j),idx]=1
        X.append(x); Z.append(np.diag(z.astype(float)))
        H[idx^((1<<j)|(1<<((j+1)%n))),idx]-=J
    return H,X,Z,par

def groups(E,F):
    u,v=np.where(abs(F)>1e-10); dif=E[u]-E[v]; order=np.argsort(dif); u=u[order];v=v[order];dif=dif[order]
    start=0
    while start<len(dif):
        end=start+1
        while end<len(dif) and abs(dif[end]-dif[start])<tol: end+=1
        ix=u[start:end]; iy=v[start:end]; freq=float(np.mean(dif[start:end])); A=coo_matrix((F[ix,iy],(ix,iy)),shape=F.shape).tocsr()
        yield freq,A
        start=end

def inspect(n,full=False):
    H,X,Z,par=spin(n); d=2**n; indices=[np.where(par==p)[0] for p in (1,-1)]; ev=[]; vec=[]
    for ii in indices:
        e,v=eigh(H[np.ix_(ii,ii)]); ev.append(e); V=np.zeros((d,len(ii)));V[ii,:]=v;vec.append(V)
    E=np.concatenate(ev); V=np.column_stack(vec); n2=d//2
    err=[]; spectrum=[]
    for sec in range(2):
        ee=ep(grid(n,sec)); pred=[]
        for occ in range(d):
            if occ.bit_count()%2!=sec:continue
            a=np.array([(occ>>k)&1 for k in range(n)]); pred.append(np.dot(ee,a-.5))
        err.append(float(np.max(abs(np.sort(pred)-ev[sec]))))
    freqs=[]; rmin=[]; z0norm=[]; z0bound=[]; completeness=[]; moments=[]
    for sec in range(2):
        U=vec[sec]; e=ev[sec]; ds=len(e); r=np.zeros((ds,ds)); q=np.zeros_like(r); loss=np.zeros_like(r); second=np.zeros_like(r); fs=[]
        for F in Z:
            ft=U.T@F@U
            for nu,A in groups(e,ft):
                B=(A.conj().T@A).toarray().real
                if abs(nu)<tol: q+=B
                else: r+=gamma*np.exp(-beta*nu/2)*B;loss+=B;second+=nu**2*B;fs.append(nu)
        freqs.append(np.unique(np.round(fs,9)))
        rmin.append(float(eigvalsh(r)[0])); z0norm.append(float(eigvalsh(q)[-1]));
        z0bound.append(float(n*np.mean(rr(grid(n,sec)))**2+8)); completeness.append(float(np.linalg.norm(q+loss-n*np.eye(ds),2))); moments.append(float(eigvalsh(second)[-1]))
        assert z0norm[-1]<=z0bound[-1]+1e-8 and moments[-1]<=(4*J)**2*n+1e-7 and completeness[-1]<1e-7
    dist=float(np.min(abs(freqs[0][:,None]-freqs[1][None,:])))
    assert dist>tol and max(err)<1e-8 and min(rmin)>-1e-8
    p=np.exp(-beta*(E-E.min()));p/=p.sum(); Az=V.T@Z[0]@V; Az0=np.where(abs(E[:,None]-E[None,:])<tol,Az,0.); Az0-=np.dot(p,np.diag(Az))*np.eye(d); W0=float(np.sum(p*np.sum(abs(Az0)**2,axis=0))); out=dict(zero_block_weight_Z=W0,N=n,spin_vs_fermion_energy_max_error=max(err),parity_nonzero_frequency_min_distance=dist,weighted_nonzero_Z_loss_min=rmin,zero_Z_square_max=z0norm,zero_Z_square_bound=z0bound,completeness_residual=max(completeness),second_moment_max=max(moments))
    if n <= 6:
        RX=np.zeros((d,d))
        for F in X:
            for nu,B in groups(E,V.T@F@V):
                RX+=gamma*np.exp(-beta*nu/2)*(B.conj().T@B).toarray().real
        out['odd_X_loss_min']=float(eigvalsh(RX)[0]);out['odd_X_loss_bound']=float(gamma*n*np.exp(-beta*g))
        assert out['odd_X_loss_min']>=out['odd_X_loss_bound']-1e-8
    for name,probe in [('ZZ',Z[0]@Z[1]),('XX',X[0]@X[1])]:
        B=V.T@probe@V; B0=np.where(abs(E[:,None]-E[None,:])<tol,B,0.)-np.dot(p,np.diag(B))*np.eye(d)
        out['zero_block_weight_'+name]=float(np.sum(p*np.sum(abs(B0)**2,axis=0)))
    if full:
        # All-site exact finite-volume Davies matrix in energy eigenbasis. Numerical Bohr grouping only.
        idd=eye(d,format='csr'); M=coo_matrix((1j*(E[:,None]-E[None,:]).reshape(-1,order='F'),(np.arange(d*d),np.arange(d*d))),shape=(d*d,d*d)).tocsr()
        for F in X+Z:
            for nu,B in groups(E,V.T@F@V):
                R=B.conj().T@B; M+=gamma*np.exp(-beta*nu/2)*(kron(B.T,B.conj().T,format='csr')-.5*kron(idd,R,format='csr')-.5*kron(R.T,idd,format='csr'))
        # Vec-column: adjoint gain B† A B -> B^T ⊗ B†.
        A=V.T@X[0]@V; p=np.exp(-beta*(E-E.min()));p/=p.sum(); v=A.reshape(-1,order='F'); times=np.linspace(0,2,21)
        tr=expm_multiply(M,v,start=0,stop=2,num=len(times),endpoint=True)
        c=np.array([np.sum(p*np.diag(A.T@w.reshape(d,d,order='F'))) for w in tr]); b=np.exp(-.5*sum(max(0,x) for x in rmin)*times)
        assert np.max(abs(c)-b)<1e-8 and abs(c[0]-1)<1e-10
        out.update(times=times.tolist(),correlation_real=c.real.tolist(),correlation_imag=c.imag.tolist(),actual_decay_bound=b.tolist(),max_bound_violation=float(max(0,np.max(abs(c)-b))))
        A=V.T@Z[0]@V;A=np.where(abs(E[:,None]-E[None,:])>=tol,A,0.)
        v=A.reshape(-1,order='F'); weight=np.sum(p*np.sum(abs(A)**2,axis=0)); tr=expm_multiply(M,v,start=0,stop=2,num=len(times),endpoint=True)
        c=np.array([np.sum(p*np.diag(A.T@w.reshape(d,d,order='F'))) for w in tr]); b=weight*np.exp(-out['odd_X_loss_bound']*times)
        assert np.max(abs(c)-b)<1e-8
        out.update(even_nonzero_correlation_real=c.real.tolist(),even_nonzero_correlation_bound=b.tolist(),even_nonzero_max_bound_violation=float(max(0,np.max(abs(c)-b))))
    return out

# two opposite monotone sign patterns with Gibbs energy density at every finite beta
sb=lambda k:np.tanh(beta*ep(k)/2)
I=quad(lambda k:ep(k),0,np.pi,epsabs=1e-11)[0]; W=quad(lambda k:ep(k)*sb(k),0,np.pi,epsabs=1e-11)[0]
ka=brentq(lambda k:2*quad(lambda x:ep(x),0,k)[0]-I-W,0,np.pi)
kb=brentq(lambda k:I-2*quad(lambda x:ep(x),0,k)[0]-W,0,np.pi)
ma=(2*quad(lambda k:rr(k),0,ka)[0]-quad(lambda k:rr(k),0,np.pi)[0])/np.pi
mb=(quad(lambda k:rr(k),0,np.pi)[0]-2*quad(lambda k:rr(k),0,kb)[0])/np.pi
mt=quad(lambda k:rr(k)*sb(k),0,np.pi)[0]/np.pi; et=-W/(2*np.pi)
assert ma>mt>mb
scars=[]
for n in (32,128,512,2048,8192):
    k=grid(n,0)[:n//2]; s1=np.where(k<ka,1.,-1.); s2=np.where(k<kb,-1.,1.)
    vals=[]
    for s in (s1,s2):
        vals.append(dict(energy_density=float(-np.dot(ep(k),s)/n),magnetization=float(2*np.dot(rr(k),s)/n)))
        assert abs(vals[-1]['energy_density']-et)*n<8*(g+J)
    scars.append(dict(N=n,low_positive=vals[0],high_positive=vals[1]))
# Explicit analytical large-N bound, using fixed count of modes in |cos k| <= 1/2.
delta=(1-math.sqrt(1-3*J*J/(4*(g+J)**2)))/6;c=delta/2
rcoef=gamma*c*math.exp(-2*beta*(g+J)); n0=max(12,math.ceil(16/delta)); n0+=n0%2
m_asym=quad(lambda k:rr(k),0,np.pi)[0]/np.pi
res=dict(parameters=dict(J=J,g=g,beta=beta,gamma=gamma),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),explicit_large_N_threshold=n0,analytic_rate_per_site=rcoef,mean_r_asymptotic=m_asym,scar_integrals=dict(energy_density=et,magnetization_gibbs=mt,magnetization_low_positive=ma,magnetization_high_positive=mb,threshold_low=ka,threshold_high=kb),scar_checks=scars,spin_checks=[inspect(n,n==4) for n in (4,6,8)])
path=Path(__file__).resolve().parent.parent/'results'/'verification_r19.json';path.parent.mkdir(exist_ok=True);path.write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2));print('R19 numerical diagnostics PASS; analytic proof independent of numerical tolerance.')
