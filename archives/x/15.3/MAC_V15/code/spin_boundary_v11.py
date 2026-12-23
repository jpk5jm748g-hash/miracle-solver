"""Local linear algebra: exact radial operator formula and independent finite differences.
All parameters are synthetic and nondimensional. No specialist solver is used.
"""
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=complex); S=np.diag([1.,0.]); T=I-S
B=[np.eye(2)[i:i+1].T@np.eye(2)[j:j+1] for i in range(2) for j in range(2)]
def linmap(f):return np.column_stack([f(x).ravel() for x in B])
def scalar(z,a,b,D,r):
    if abs(z)<1e-14:return 1.,0.
    q=np.sqrt(complex(z)/D)
    def w(r):return np.cosh(q*(b-r))-np.sinh(q*(b-r))/(q*b)
    wa=w(a);dw=-q*np.sinh(q*(b-a))+np.cosh(q*(b-a))/b
    return a*w(r)/(r*wa),D*(1/a-dw/wa)
def spectral(H,K,Kd,a,b,D,lam,r):
    E,U=np.linalg.eigh(H)
    z=lam-1j*(E[:,None]-E[None,:]); F=np.zeros((2,2),complex); Z=F.copy()
    for i in range(2):
        for j in range(2): F[i,j],Z[i,j]=scalar(z[i,j],a,b,D,r)
    f=lambda X,W:U@(W*(U.conj().T@X@U))@U.conj().T
    L=linmap(lambda X:f(X,Z)+(K@X+X@K)/2)
    X=np.linalg.solve(L,Kd.ravel()).reshape(2,2)
    return f(X,F),float(np.linalg.norm(L@X.ravel()-Kd.ravel(),np.inf))
def fd(H,K,Kd,a,b,D,lam,n):
    r=np.linspace(a,b,n+1);h=(b-a)/n; J=np.eye(4); C=linmap(lambda X:1j*(H@X-X@H)-lam*X); A=linmap(lambda X:(K@X+X@K)/2)
    M=lil_matrix((4*(n+1),4*(n+1)),dtype=complex); rhs=np.zeros(4*(n+1),complex)
    def setb(i,j,Q):M[4*i:4*(i+1),4*j:4*(j+1)]=Q
    setb(0,0,-3*D/(2*h)*J-A);setb(0,1,2*D/h*J);setb(0,2,-D/(2*h)*J);rhs[:4]=-Kd.ravel()
    for i in range(1,n):
        setb(i,i-1,D*(1/h**2-1/(r[i]*h))*J);setb(i,i,C-2*D/h**2*J);setb(i,i+1,D*(1/h**2+1/(r[i]*h))*J)
    setb(n,n,3/(2*h)*J);setb(n,n-1,-2/h*J);setb(n,n-2,1/(2*h)*J)
    return spsolve(M.tocsr(),rhs).reshape(n+1,2,2)[n//2]
def main():
    cases=[]; a=1.;b=2.;D=1.;r=1.5
    for omega in [0.,.5,2.,8.]:
        for kt in [0.,.3,3.]:
            H=np.array([[0.,omega/2],[omega/2,.4]])
            K=2*S+kt*T
            lam=.15
            X,res=spectral(H,K,2*S,a,b,D,lam,r)
            Xt,_=spectral(H,K,kt*T,a,b,D,lam,r)
            # Total loss is bulk killing, by the backward identity.
            Xtot,_=spectral(H,K,K,a,b,D,lam,r)
            eig=np.linalg.eigvalsh((X+X.conj().T)/2)
            assert eig[0]>-1e-11 and eig[-1]<1+1e-11
            assert np.max(abs(X+Xt-Xtot))<1e-11
            assert np.linalg.eigvalsh((I-Xtot+(I-Xtot).conj().T)/2)[0]>-1e-11
            errs=[float(np.max(abs(fd(H,K,2*S,a,b,D,lam,n)-X))) for n in [100,200,400]]
            assert errs[-1]<3e-5
            cases.append(dict(omega=omega,kappa_t=kt,lambda_bulk=lam,initial_S_target=float(X[0,0].real),initial_S_competing=float(Xt[0,0].real),initial_S_bulk_loss=float(1-Xtot[0,0].real),initial_T_target=float(X[1,1].real),matrix_residual=res,fd_errors=errs,eigenvalues=eig.tolist()))
    bright=[]
    for omega in [.5,2.,8.]:
        H=np.array([[0.,omega/2],[omega/2,.4]])
        X,res=spectral(H,2*S,2*S,a,b,D,0.,r)
        assert np.max(abs(X-I))<1e-10
        bright.append(dict(omega=omega,max_identity_error=float(np.max(abs(X-I))),residual=res))
    # Uncoupled triplet is dark: restrict to singlet, for which eventual yield is one.
    out=dict(provenance='Synthetic nondimensional local linear algebra; FD cross-check is not interval certification.',a=a,b=b,D=D,r=r,kappa_s=2.,cases=cases,bright_no_bulk_killing=bright,max_fd_error_400=max(c['fd_errors'][-1] for c in cases),max_matrix_residual=max(c['matrix_residual'] for c in cases))
    (ROOT/'results/spin_boundary_v11.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
