"""R31 reproduction. Exact rational constants; original magnetic Bloch/torus
matrix checks with ordinary floating-point arithmetic (not interval spectra or
thermodynamic dc estimates). Run from any directory with Python/NumPy/SciPy.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import json, platform
import numpy as np
import scipy
from scipy.linalg import eigh

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261214)
g=F(1,200)
root_gap=4*F(6,32)**3
contradiction=g+g*g*F(44,3)**3/4
assert root_gap==F(27,1024) and contradiction<root_gap
# Axial cosine moments are exact by the constant coefficient of
# ((z+z^-1)/2)^j; sin^2(q)=1-cos^2(q).
def avg_c(j):
    return F(comb(j,j//2),2**j) if j%2==0 else F(0)
def avg_sin2_c(j):
    return avg_c(j)-avg_c(j+2)
G=[[12*avg_sin2_c(i+j)-8*avg_sin2_c(i+j+1)+2*avg_sin2_c(i+j+2) for j in range(2)] for i in range(2)]
v=[4*avg_sin2_c(i)-2*avg_sin2_c(i+1) for i in range(2)]
assert G==[[F(25,4),F(-1)],[F(-1),F(13,8)]] and v==[F(2),F(-1,4)]
det=G[0][0]*G[1][1]-G[0][1]**2
coef=[(G[1][1]*v[0]-G[0][1]*v[1])/det,(G[0][0]*v[1]-G[0][1]*v[0])/det]
trial=sum(a*b for a,b in zip(coef,v))
window=(5*F(2,3)*trial-1)/4
assert coef==[F(96,293),F(14,293)] and trial==F(377,586)>F(16,25)
assert window==F(503,1758)>F(17,60)
# Original 8x8 magnetic Bloch Hamiltonian. Theta is the physical x seam.
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]);I2=np.eye(2)
Tx=(sz-1j*sx)/2

def bloch(kappa,q,theta):
    h=np.zeros((8,8),complex)
    for i in range(4):
        a=slice(2*i,2*i+2);j=(i+1)%4;z=slice(2*j,2*j+2)
        ky=kappa+np.pi/2*i
        h[a,a]=(np.cos(q)-2+np.cos(ky))*sz+np.sin(ky)*sy
        t=Tx*np.exp(1j*theta*(i==3));h[a,z]=t;h[z,a]=t.conj().T
    return h
min_straddle=float('inf'); max_det=0.; max_trace=0.; j0_sum=0.;y2_sum=0.;blocks=0
for kappa,q,theta in product(*(2*np.pi*(np.arange(16)+shift)/16 for shift in (.13,.29,.41))):
    h=bloch(kappa,q,theta);E,U=eigh(h);K=U.conj().T@np.kron(np.eye(4),-np.sin(q)*sz)@U
    x=(2-np.cos(q))**2;c=np.cos(4*kappa);d=np.cos(theta)
    D=x*(x**3-2*x*(1+c)+2*(c-1))+(1-d)*(2*x*(x-1)+(1-c)/4)
    max_det=max(max_det,abs(np.prod(E)-D));max_trace=max(max_trace,abs(np.sum(E**2)-8*(x+2)))
    gap=E[:,None]-E[None,:];cross=(E[:,None]>=0)&(E[None,:]<0)
    if np.any(cross):
        min_straddle=min(min_straddle,float(gap[cross].min()))
        y2_sum+=float(np.sum(abs(K[cross]/gap[cross])**2))/4
    j0_sum+=float(np.sum(abs(K[abs(gap)<1e-10])**2))/4
    blocks+=1
assert min_straddle>float(g) and max_det<1e-8 and max_trace<1e-10
# Periodic original 4x4x8 lattice with a generic axial twist; this avoids
# exact finite-grid Fermi zeros. Contact and current are derivatives of
# h_phi = h0 with a uniform extra phase on all forward z bonds.
shape=(4,4,8);sites=list(product(*(range(n) for n in shape)));idx={p:i for i,p in enumerate(sites)};N=len(sites)
h0=np.zeros((2*N,2*N),complex);k=h0.copy();dz=h0.copy();Sz=h0.copy()
hops=[Tx,(sz-1j*sy)/2,sz/2];twist=.17/shape[2]
for p,i in idx.items():
    a=slice(2*i,2*i+2);h0[a,a]=-2*sz
    for j in range(3):
        r=list(p);r[j]=(r[j]+1)%shape[j];c=slice(2*idx[tuple(r)],2*idx[tuple(r)]+2)
        phase=np.exp(1j*(np.pi/2*p[0]*(j==1)+twist*(j==2)))
        T=hops[j]*phase;h0[a,c]=T;h0[c,a]=T.conj().T
        if j==2:
            k[a,c]=1j*T;k[c,a]=k[a,c].conj().T;dz[a,c]=-T;dz[c,a]=-T.conj().T;Sz[a,c]=phase*I2
n2=lambda A:float(np.vdot(A,A).real/N)
inr=lambda A,B:float(np.vdot(A,B).real/N)
assert abs(n2(k)-1)<1e-12
E0,U0=eigh(h0);K0=U0.conj().T@k@U0;D0=U0.conj().T@dz@U0
P0=U0[:,E0<0]@U0[:,E0<0].conj().T
x0=E0[:,None]-E0[None,:];cross0=(E0[:,None]>=0)&(E0[None,:]<0)
A0=(np.eye(2*N)-P0)@k@P0
Y0=np.zeros_like(K0);Y0[cross0]=K0[cross0]/x0[cross0];Y=U0@Y0@U0.conj().T
y2=n2(Y);y=y2**.5
assert n2(h0@Y-Y@h0-A0)<1e-22
assert y<=1/(np.sqrt(2)*float(g))+1e-10
J0=U0@np.where(abs(x0)<1e-10,K0,0)@U0.conj().T;j0=n2(J0)
assert n2(h0@J0-J0@h0)<1e-22 and abs(inr(k,J0)-j0)<1e-11
# Independent exact mean commutator calculation as sum over site indicators.
def site_cost(X):
    total=0.
    for i in range(N):
        P=np.zeros(2*N);P[2*i:2*i+2]=1
        total+=n2((P[:,None]-P[None,:])*X)
    blockdiag=sum(np.linalg.norm(X[2*i:2*i+2,2*i:2*i+2])**2 for i in range(N))/N
    rhs=2*(n2(X)-blockdiag)
    assert abs(total-rhs)<1e-10
    return total
costY=site_cost(Y);costJ=site_cost(J0)
Fz=(Sz-Sz.conj().T)/(2j);Cz=(Sz+Sz.conj().T)/2
B1=Fz@h0;B2=Cz@B1
Gnum=[[inr(A,B) for B in (B1,B2)] for A in (B1,B2)]
vnum=[inr(k,A) for A in (B1,B2)]
# Lz=8 resolves all these cosine monomials exactly, independent of twist.
assert np.max(abs(np.array(Gnum)-np.array(G,dtype=float)))<1e-10
assert np.max(abs(np.array(vnum)-np.array(v,dtype=float)))<1e-10

def optical_bS(E,K,D,b):
    x=E[:,None]-E[None,:];cross=(E[:,None]>=0)&(E[None,:]<0)
    return float(np.sum(D.diagonal().real[E<0])/N-2*np.sum(abs(K[cross])**2*x[cross]/(x[cross]**2+b*b))/N)
def Q(E,K,b):
    x=E[:,None]-E[None,:]
    return float(np.sum(abs(K)**2*b*b/(b*b+x*x))/N)
checks=[];max_split=0.;max_resolvent=0.;max_center=0.
# Four strengths, paired +/- Gaussian arrays, three positive broadenings.
# Verify the deterministic algebra samplewise and the centered cancellation
# in paired arithmetic. Exact ensemble bounds follow from the proof, not
# from treating these finitely many samples as the Gaussian expectation.
for s in (.0001,.01,.1,.5):
    xi=rng.normal(size=N)
    center_pair=[]
    for sign in (-1,1):
        V=np.diag(np.repeat(sign*s*xi,2));h=h0+V;E,U=eigh(h);K=U.conj().T@k@U;D=U.conj().T@dz@U
        P=U[:,E<0]@U[:,E<0].conj().T;A=(np.eye(2*N)-P)@k@P
        CY=h@Y-Y@h;R=A-CY;CdeltaY=V@Y-Y@V
        rnorm=n2(R)**.5;pnorm=n2(P-P0)**.5;gap=E[:,None]-E[None,:]
        YE=U.conj().T@Y@U;RE=U.conj().T@R@U;AE=U.conj().T@A@U
        center=inr(Y,CdeltaY);center_pair.append(center)
        assert rnorm<=2*pnorm+n2(CdeltaY)**.5+1e-10
        for b in (.01,.1,1.):
            f=gap/(gap*gap+b*b);f0=x0/(x0*x0+b*b)
            Factual=float(np.sum(abs(AE)**2*f)/N)
            Fexp=inr(Y,CY)-b*b*float(np.sum(abs(YE)**2*f)/N)+2*float(np.sum((YE.conj()*RE).real*gap*f)/N)+float(np.sum(abs(RE)**2*f)/N)
            max_split=max(max_split,abs(Factual-Fexp));assert abs(Factual-Fexp)<1e-10
            # Difference of the two f_b terms: resolvent identity upper
            # bound using the actual commutator cost of the clean trials.
            lhs=b*b*abs(float(np.sum(abs(YE)**2*f)/N-np.sum(abs(Y0)**2*f0)/N))
            rhs=0.
            for z in (1j*b,-1j*b):
                Yz=U0@(Y0/(x0-z))@U0.conj().T
                rhs+=b*y*n2(V@Yz-Yz@V)**.5/2
            max_resolvent=max(max_resolvent,lhs-rhs);assert lhs<=rhs+1e-10
            observed=abs(optical_bS(E,K,D,b)-optical_bS(E0,K0,D0,b))
            bound=np.sqrt(2)*pnorm+4*y*rnorm+rnorm*rnorm/b+2*abs(center)+2*rhs
            assert observed<=bound+1e-10
            # Variational filter bounds for the actual sample (rather
            # than replacing sample commutator norm by its expectation).
            q=Q(E,K,b);delta=np.sqrt(b*b+2*s*s)
            Yd=U0@(K0*x0/(x0*x0+delta*delta))@U0.conj().T
            upper=n2(k-(h@Yd-Yd@h))+b*b*n2(Yd)
            lower=j0*j0/(j0+n2(h@J0-J0@h)/(b*b))
            assert lower<=q+1e-10 and q<=upper+1e-10
            # Exact decomposition of the Gaussian upper objective for
            # +/- pairing, using the realized commutator cost.
            clean_obj=n2(k-(h0@Yd-Yd@h0))+b*b*n2(Yd)
            random_cost=n2(V@Yd-Yd@V)
            cross_term=-2*inr(k-(h0@Yd-Yd@h0),V@Yd-Yd@V)
            assert abs(upper-(clean_obj+random_cost+cross_term))<1e-10
            checks.append(dict(s=s,sign=sign,b=b,observed_optical_difference=observed,samplewise_bound=bound,Q_sample=q,lower_sample=lower,upper_sample=upper,clean_filter_at_delta=Q(E0,K0,delta)))
    max_center=max(max_center,abs(sum(center_pair)))
    assert abs(sum(center_pair))<1e-10
out=dict(seed=20261214,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
    exact=dict(g=str(g),root_gap=str(root_gap),contradiction_bound=str(contradiction),gram=[[str(x) for x in row] for row in G],overlap=list(map(str,v)),coef=list(map(str,coef)),j0_lower=str(trial),window_lower=str(window)),
    bloch=dict(blocks=blocks,min_straddling_gap_sample=min_straddle,max_determinant_abs_error=max_det,max_trace_abs_error=max_trace,j0_quadrature=j0_sum/blocks,y2_quadrature=y2_sum/blocks),
    torus=dict(shape=shape,orbitals=2*N,j0_finite=j0,y2=y2,costY=costY,costJ=costJ,gram=Gnum,overlap=vnum),
    sample_check_groups=len(checks),max_quadratic_split_error=max_split,max_resolvent_excess=max_resolvent,max_center_pair_error=max_center,checks=checks,
    scope='Exact rational constants; ordinary floating-point finite matrices and magnetic quadrature. Sample checks are not estimates with certified thermodynamic or zero-frequency error. No external solver.')
(ROOT/'data/r31_verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='checks'},indent=2))
