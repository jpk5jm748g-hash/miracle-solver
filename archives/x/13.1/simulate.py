"""Reproducible dense reference tests (not quantum hardware, not interval numerics)."""
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, block_diag
from scipy.special import jv, gammaln
from scipy.stats import poisson

X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1.,-1.]).astype(complex); I=np.eye(2,dtype=complex)
C=lambda a,b:a@b-b@a
norm=lambda a:float(np.linalg.norm(a,2))

def product(A,B,t,r):
    h=t/r
    L=np.linalg.matrix_power(expm(-1j*h*A)@expm(-1j*h*B),r)
    S=np.linalg.matrix_power(expm(-1j*h*A/2)@expm(-1j*h*B)@expm(-1j*h*A/2),r)
    b1=t*t*norm(C(A,B))/(2*r)
    b2=abs(t)**3*(norm(C(A,C(A,B)))/24+norm(C(B,C(A,B)))/12)/r**2
    return L,S,b1,b2

def trotter(A,B,t):
    U=expm(-1j*t*(A+B)); rows=[]
    for r in [1,2,4,8,16,32,64]:
        L,S,b1,b2=product(A,B,t,r)
        e1,e2=norm(L-U),norm(S-U)
        assert e1<=b1+1e-11 and e2<=b2+1e-11
        rows.append(dict(r=r,lie=e1,lie_bound=b1,strang=e2,strang_bound=b2))
    return rows

def pauli(n,i,P):
    q=np.array([[1]],complex)
    for j in range(n): q=np.kron(q,P if i==j else I)
    return q

def ring(n,twist=1):
    zz=sum((twist if i==n-1 else 1)*pauli(n,i,Z)@pauli(n,(i+1)%n,Z) for i in range(n))
    xx=sum(pauli(n,i,X) for i in range(n))
    return .45*zz,.7*xx

def walk():
    weights=np.array([.7,1.1]); alpha=sum(weights); g=np.sqrt(weights/alpha); H=.7*X+1.1*Z
    J=np.kron(g[:,None],I); R=2*J@J.conj().T-np.eye(4); S=block_diag(X,Z); W=R@S
    T0=I; T1=H/alpha; checks=[]
    for k in range(13):
        if k==0: Tk=T0
        elif k==1: Tk=T1
        else: Tk=2*(H/alpha)@T1-T0; T0,T1=T1,Tk
        e=norm(J.conj().T@np.linalg.matrix_power(W,k)@J-Tk)
        assert e<1e-12; checks.append(e)
    z=alpha*.8; target=expm(-1j*.8*H); rows=[]
    for K in [2,4,6,8,10,12]:
        P=jv(0,z)*I
        for k in range(1,K+1):P=P+2*(-1j)**k*jv(k,z)*(J.conj().T@np.linalg.matrix_power(W,k)@J)
        # |J_k(z)| <= (|z|/2)^k/k! for real z, integral representation.
        b=2*np.exp(abs(z)/2+(K+1)*np.log(abs(z)/2)-gammaln(K+2))
        e=norm(P-target); assert e<=b+1e-12
        rows.append(dict(K=K,error=e,bound=float(b)))
    return dict(unitarity=norm(W.conj().T@W-np.eye(4)),max_cheb_residual=max(checks),polynomial=rows)

def torus():
    # L=2pi, hbar=m=1, fixed Fourier momentum k=(1,2,-1).
    k=np.array([1,2,-1]); E=float(k@k/2); rows=[]
    for N in [8,16,32,64,128]:
        a=2*np.pi/N; Ed=float(np.sum(1-np.cos(k*a))/a**2); b=float(a*a*np.sum(k**4)/24)
        assert abs(E-Ed)<=b+1e-12
        rows.append(dict(N=N,energy=Ed,error=E-Ed,bound=b))
    # Bloch spectrum of a 7-site ring; twisted real line bundle (pi flux).
    twist=[]
    for theta in [0,np.pi]:
        n=7; H=np.zeros((n,n),complex)
        for i in range(n-1):H[i,i+1]=H[i+1,i]=-1
        H[-1,0]=-np.exp(1j*theta); H[0,-1]=H[-1,0].conjugate()
        exact=np.sort(-2*np.cos((2*np.pi*np.arange(n)+theta)/n)); err=float(np.max(abs(np.linalg.eigvalsh(H)-exact)))
        assert err<1e-12; twist.append(dict(theta=float(theta),spectrum=exact.tolist(),residual=err))
    return dict(dispersion=rows,twist=twist)

def gaussian():
    # Spectral filter on a finite array; analytic norm bound with maximum initial H^s norm.
    ks=np.arange(-64,65); c=np.exp(-ks**2/30).astype(complex); c/=np.linalg.norm(c); rows=[]
    for M in [4,8,12,16]:
        tail=float(np.linalg.norm(c[np.abs(ks)>M])); b=float(np.linalg.norm(ks*c)/(M+1)); assert tail<=b+1e-12
        rows.append(dict(M=M,tail=tail,sobolev_bound=b))
    return rows

def boson():
    # Exact coherent state for H=g(a+a^dagger), vacuum initial, g=.6 and t=2.
    g=.6;t=2.; mu=(g*t)**2; rows=[]
    for N in [2,4,8,12,16]:
        a=np.diag(np.sqrt(np.arange(1,N+1)),1); H=g*(a+a.T); psi=expm(-1j*t*H)[:,0]
        j=np.arange(N+1); exact=np.exp(-mu/2+j*np.log(g*t)-gammaln(j+1)/2)*(-1j)**j
        tail=float(poisson.sf(N,mu)); err=float(np.sqrt(np.linalg.norm(exact-psi)**2+tail))
        # P U error <= integral |g|sqrt(N+1)|c_{N+1}(s)| ds, drop exp(-g^2s^2/2).
        leak=g*np.sqrt(N+1)*t*(g*t)**(N+1)*np.exp(-gammaln(N+2)/2)/(N+2)
        b=float(np.sqrt(tail)+leak); assert err<=b+1e-12
        rows.append(dict(N=N,error=err,bound=b,tail_probability=tail))
    return rows

def reconstruction():
    h=np.array([.3,-.4,.8]); P=[X,Y,Z]; H=sum(v*p for v,p in zip(h,P))
    # Superoperator transfer derivative: dR_ij/dt = Tr(P_i (-i[H,P_j]))/2.
    M=np.array([[np.trace(p@(-1j*C(q,r))).real/2 for q in P] for p in P for r in P]); rows=[]
    for dt in [.1,.01,.001]:
        U=expm(-1j*dt*H); transfer=np.array([np.trace(p@(U@r@U.conj().T-r)).real/(2*dt) for p in P for r in P]); est=np.linalg.lstsq(M,transfer,rcond=None)[0]
        b=2*norm(H)**2*dt*3/np.linalg.svd(M,compute_uv=False)[-1]; e=float(np.linalg.norm(est-h)); assert e<=b+1e-12
        rows.append(dict(dt=dt,estimate=est.tolist(),error=e,bound=float(b)))
    return dict(sigma_min=float(np.linalg.svd(M,compute_uv=False)[-1]),rows=rows)

def main():
    A,B=.7*X,1.1*Z
    data=dict(provenance='local dense classical reproducibility tests; IEEE floating point, not interval or external solver',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,one_qubit=trotter(A,B,1.),ring_periodic=trotter(*ring(4),1.),ring_twisted=trotter(*ring(4,-1),1.),qubitization=walk(),torus=torus(),gaussian=gaussian(),boson=boson(),reconstruction=reconstruction())
    Path(__file__).with_name('results.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({k:len(v) if isinstance(v,list) else 'ok' for k,v in data.items()}));print('PASS (floating-point tests)')
if __name__=='__main__':main()
