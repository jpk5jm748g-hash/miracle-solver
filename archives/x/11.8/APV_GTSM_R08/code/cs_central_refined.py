"""Public Cs ionic central direct-Hartree Dirac benchmark.
Scalar X2C closed-shell reference density; central direct potential only.
No exchange, relaxation, core polarization or correlated APV. Not a physical precision prediction."""
import sys,json
import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.special import erf
from scipy.linalg import eigh,block_diag
from pyscf import gto,scf,lib
import pyscf, scipy
lib.num_threads(2)
c=lib.param.LIGHT_SPEED; R=4.8/52917.7210903; sig=R/np.sqrt(3)
def mesh(nr):
    global r,x,w
    x=np.linspace(np.log(1e-8),np.log(500.),nr); r=np.exp(x)
    w=np.ones(nr);w[1:-1:2]=4;w[2:-1:2]=2;w*=r*(x[1]-x[0])/3
mesh(18001)
def integrate(y): return np.tensordot(w,y,axes=(0,0))
def core():
    mol=gto.M(atom="Cs 0 0 0",unit="Bohr",basis="ano-rcc@8s7p5d2f",charge=1,spin=0,nucmod="G",verbose=0)
    mol.set_nuc_mod(0,3/(2*R*R))
    mf=scf.RHF(mol).sfx2c1e();mf.conv_tol=1e-10
    E=mf.kernel(); assert mf.converged
    dm=mf.make_rdm1()
    xyz=np.zeros((len(r),3));xyz[:,2]=r
    ao=mol.eval_gto("GTOval_sph",xyz)
    den=np.einsum("ij,jk,ik->i",ao,dm,ao)
    n=4*np.pi*r*r*den
    N=cumulative_simpson(n*r,x=x,initial=0)
    j=cumulative_simpson(n,x=x,initial=0); J=j-j[-1]
    return -55*erf(r/(np.sqrt(2)*sig))/r+N/r-J,dict(energy_Eh=float(E),electrons_integrated=float(N[-1]),tail_rV=float(((-55*erf(r/(np.sqrt(2)*sig))/r+N/r-J)*r)[-1]))

def basis(k,n):
    ell=0 if k==-1 else 1
    ex=np.geomspace(1e-5,2e10,n)
    P=r[:,None]**(ell+1)*np.exp(-r[:,None]**2*ex)
    P/=np.sqrt(integrate(P*P))
    Q=P*((ell+1+k)/r[:,None]-2*r[:,None]*ex)/(2*c)
    qnorm=np.sqrt(integrate(Q*Q)); Q/=qnorm
    dP=P*((ell+1)/r[:,None]-2*r[:,None]*ex)
    u=(ell+1+k)/r[:,None]-2*r[:,None]*ex
    dQ=(dP*u+P*(-(ell+1+k)/r[:,None]**2-2*ex))/(2*c*qnorm)
    return P,Q,dP,dQ
def gram(A,B,f=1.):
    return A.T@(B*(w*f)[:,None])
def solve(k,n):
    P,Q,dP,dQ=basis(k,n); S1=gram(P,P);S2=gram(Q,Q)
    S=block_diag(S1,S2)
    # Derivative of normalized P, for the off-diagonal coupling.
    ell=0 if k==-1 else 1; ex=np.geomspace(1e-5,2e10,n)
    dPk=P*((ell+1+k)/r[:,None]-2*r[:,None]*ex)
    L=c*gram(dPk,Q)
    H=np.block([[gram(P,P,V),L],[L.T,gram(Q,Q,V-2*c*c)]])
    sv,U=eigh(S); keep=sv>1e-11
    X=U[:,keep]/np.sqrt(sv[keep])
    h=X.T@H@X
    e,C=eigh((h+h.T)/2); C=X@C
    ix=np.where((e>-c*c)&(e<0))[0]
    # all positive-energy branch states retained for response, including box pseudostates
    pos=np.where(e>-c*c)[0]; e=e[pos]; C=C[:,pos]
    G=P@C[:n]; F=Q@C[n:]
    res1=(V[:,None]-e)*G+c*(-dQ@C[n:]+k*F/r[:,None])
    res2=c*(dP@C[:n]+k*G/r[:,None])+(V[:,None]-2*c*c-e)*F
    residuals=np.sqrt(integrate(res1*res1+res2*res2))
    return e,G,F,dict(radial_residual_first9_Eh=residuals[:9].tolist(),negative_bound_count=len(ix),metric_error=float(np.max(abs(C.T@S@C-np.eye(len(e))))),S_min=float(sv.min()))

GF=2.2225161464300974e-14; QW=-73.23
def case(n):
    es,Ps,Qs,ms=solve(-1,n); ep,Pp,Qp,mp=solve(1,n)
    # Exclude five s and four p core radial levels of this central model.
    a,b=5,6; assert es[b]<0 and ep[4]<0
    D=(gram(Pp,Ps,r)+gram(Qp,Qs,r))/3
    W=GF*QW/(2*np.sqrt(2))*(gram(Pp,Qs,rho)-gram(Qp,Ps,rho))
    ix=np.arange(4,len(ep))
    val1=D[ix,b]*W[ix,a]/(es[a]-ep[ix])
    val2=-W[ix,b]*D[ix,a]/(es[b]-ep[ix])
    return dict(n=n,s_energies=es[:9].tolist(),p_energies=ep[:8].tolist(),delta_7s6s_Eh=float(es[b]-es[a]),weak_response_abs_ea0=float(abs(np.sum(val1+val2))),lowest_p_term_abs_ea0=float(abs((val1+val2)[0])),metrics_s=ms,metrics_p=mp)
out=dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,python=sys.version,cases=[])
for nr,n in [(18001,60),(18001,78),(36001,78),(36001,92)]:
    mesh(nr);V,meta=core();assert abs(meta["electrons_integrated"]-54)<1e-6
    rho=np.exp(-r*r/(2*sig*sig))/((2*np.pi)**1.5*sig**3)
    z=case(n);z["radial_nodes"]=nr;z["core"]=meta;out["cases"].append(z);print("RESULT",json.dumps(z),flush=True)
print("ALL",json.dumps(out),flush=True)
open("cs-central-refined.json","w").write(json.dumps(out,indent=2))
