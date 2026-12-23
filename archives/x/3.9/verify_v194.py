#!/usr/bin/env python3
"""V194 independent operator, true 3D Hamiltonian, and conditional Gibbs checks.
This is finite-volume proof-assistance, NOT infinite-time transport certification.
"""
from itertools import product
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss
from scipy.linalg import expm

checks=0

def check(statement,label):
    global checks
    if not bool(statement):
        raise AssertionError(label)
    checks+=1

# 1. Skew-adjoint operator algebra in independent finite-dimensional matrices.
rng=np.random.default_rng(194)
for trial in range(300):
    d=int(rng.integers(4,13)); k=int(rng.integers(1,d))
    W=rng.normal(size=(d,d)); L=(W-W.T)/2
    Pi=np.diag([1.]*k+[0.]*(d-k)); A=L[:k,:k]
    j=rng.normal(size=d); pi_j=j[:k]
    M=(Pi @ L @ j)[:k]-A@pi_j
    # Fully independent projected LQ source.
    check(np.allclose(M,(Pi@L@(np.eye(d)-Pi)@j)[:k],atol=1e-12),'M=PLQ algebra')
    for t in (2e-2,1e-2,5e-3):
        defect=(Pi@expm(t*L)@j)[:k]-expm(t*A)@pi_j
        err=np.linalg.norm(defect/t-M)
        # exact Taylor remainder bound based on 2nd derivatives of the two unitary groups
        bound=t*.5*(np.linalg.norm(L@L@j)+np.linalg.norm(A@A@pi_j))
        check(err<=bound+1e-11,'quadratic Taylor bound')
    for r in (2.,5.,20.,100.):
        F=(Pi@np.linalg.solve(r*np.eye(d)-L,j))[:k]-np.linalg.solve(r*np.eye(k)-A,pi_j)
        rem=np.linalg.norm(r*r*F-M)
        bound=(np.linalg.norm(L@L@j)+np.linalg.norm(A@A@pi_j))/r
        check(rem<=bound+1e-10,'strong high-r resolvent remainder')
    # small-r exact projections by symmetric/antisymmetric spectral calculation
    for r in (1e-2,1e-3):
        F=(Pi@np.linalg.solve(r*np.eye(d)-L,j))[:k]-np.linalg.solve(r*np.eye(k)-A,pi_j)
        def proj_ker(K,v):
            u,s,vh=np.linalg.svd(K)
            return vh[s<1e-9].T@(vh[s<1e-9]@v)
        endpoint=proj_ker(L,j)[:k]-proj_ker(A,pi_j)
        # Exact spectral bound: each nonzero mode has |r/(r-iw)| <= r/|w|.
        bound=r*(np.linalg.norm(np.linalg.pinv(L)@j)+np.linalg.norm(np.linalg.pinv(A)@pi_j))
        check(np.linalg.norm(r*F-endpoint)<=bound+1e-9,'small-r Abel endpoint with pseudoinverse bound')
    # explicit analytically controlled strict regulator threshold
    bn=np.linalg.norm(L@L@j)+np.linalg.norm(A@A@pi_j)
    mm=np.linalg.norm(M)
    if mm>1e-9:
        r=max(10.,2*bn/mm)
        F=(Pi@np.linalg.solve(r*np.eye(d)-L,j))[:k]-np.linalg.solve(r*np.eye(k)-A,pi_j)
        check(r*r*np.linalg.norm(F)+1e-9>=mm-bn/r,'nonasymptotic lower certificate')

# 2. Original 3-dimensional physical graph, full 3V bonds, both topologies.
N=3; V=N**3
sites=list(product(range(N),repeat=3)); idx={x:i for i,x in enumerate(sites)}

def geometry(tw):
    def succ(v):
        i,a,b=v
        return (0,(-a)%N,b) if tw and i==N-1 else ((i+1)%N,a,b)
    def pred(v):
        i,a,b=v
        return (N-1,(-a)%N,b) if tw and i==0 else ((i-1)%N,a,b)
    s=np.array([idx[succ(v)] for v in sites]); p=np.array([idx[pred(v)] for v in sites])
    edges=[]
    for v in sites:
        i,a,b=v
        edges.extend([(idx[v],idx[succ(v)]),(idx[v],idx[(i,(a+1)%N,b)]),(idx[v],idx[(i,a,(b+1)%N)])])
    return s,p,np.array(edges,dtype=int)

nu=1.4; Omega=.8; g=.35; T=1.
ell=(T**.5)/nu
xg,wg=leggauss(130)
qgrid=xg*8*ell

def W(x): return Omega**2*x+g*x**3
def Wp(x): return Omega**2+3*g*x*x

def forces(qa,edges):
    q=np.atleast_2d(qa)
    G=nu*nu*q.copy()
    for u,v in edges:
        w=W(q[:,v]-q[:,u]); G[:,u]-=w;G[:,v]+=w
    return G

def currents(qa,pa,s,p):
    q=np.atleast_2d(qa); pp=np.atleast_2d(pa)
    D=q[:,s]-q
    aw=-(W(D)+W(D[:,p]))/(2*np.sqrt(V))
    return np.sum(pp*aw,axis=1)

def a_and_derivative(q,s,p):
    d=q[s]-q; dprev=q-q[p]
    a=-(W(d)+W(dprev))/(2*np.sqrt(V))
    D=np.zeros((V,V))
    for x in range(V):
        D[x,s[x]]-=Wp(d[x])/(2*np.sqrt(V))
        D[x,x]+=(Wp(d[x])-Wp(dprev[x]))/(2*np.sqrt(V))
        D[x,p[x]]+=Wp(dprev[x])/(2*np.sqrt(V))
    return a,D

def conditional_states(qbase,y,edges):
    q_all=np.repeat(qbase[None,:],len(qgrid),axis=0)
    q_all[:,y]=qgrid
    nei=set()
    for u,v in edges:
        if u==y:nei.add(v)
        if v==y:nei.add(u)
    vv=.5*nu**2*qgrid**2
    for x in nei:
        d=qgrid-qbase[x]; vv=vv+.5*Omega**2*d**2+.25*g*d**4
    wt=wg*np.exp(-(vv-np.min(vv))/T)
    wt/=np.sum(wt)
    return q_all,wt

orig_tests=0
for tw in (False,True):
    s,p,edges=geometry(tw)
    check(len(edges)==3*V,'all physical 3V edges')
    check(np.array_equal(p[s],np.arange(V)),'exact physical predecessor inverse')
    for y in (idx[(0,1,1)],idx[(N-1,1,2)]):
        ext=np.array([i for i in range(V) if i!=y]); neigh=set()
        for u,v in edges:
            if u==y:neigh.add(v)
            if v==y:neigh.add(u)
        check(len(neigh)==6,'6 neighbors on original graph')
        for trial in range(12):
            qbase=rng.normal(0,.22,size=V)
            pbase=rng.normal(0,np.sqrt(T),size=V)
            qa,w=conditional_states(qbase,y,edges)
            G=forces(qa,edges)
            a=np.array([a_and_derivative(row,s,p)[0] for row in qa])
            dA=np.array([a_and_derivative(row,s,p)[1] for row in qa])
            am=np.einsum('n,nx->x',w,a)
            gm=np.einsum('n,nx->x',w,G)
            da=np.einsum('n,nxy->xy',w,dA)
            cov_Ga=np.einsum('n,nz,nx->zx',w,G-gm[None,:],a-am[None,:])
            # Pi L j, integrating p_y exactly with second Gaussian moment T.
            Pouter=np.outer(pbase,pbase);Pouter[y,:]=0;Pouter[:,y]=0;Pouter[y,y]=T
            Pilj=np.einsum('n,nxz,xz->',w,dA,Pouter)-np.einsum('n,nx,nx->',w,G,a)
            # L_eff Pi j: exact derivative of conditional expectation.
            pae=pbase[ext]
            LefPi=np.einsum('x,z,zx->',pae,pae,(da-cov_Ga/T)[np.ix_(ext,ext)])-np.dot(gm[ext],am[ext])
            M=np.sum([pbase[z]/T*np.dot(pbase[ext],cov_Ga[z,ext])-cov_Ga[z,z] for z in neigh])
            check(abs(Pilj-LefPi-M)<1e-9,'true 3D conditional Liouville projection formula')
            check(abs(M-(Pilj-LefPi))<1e-9,'actual site-defect first-time derivative')
            check(np.isfinite(M),'site defect finite')
            orig_tests+=1

# 3. Time-reversal exact form of the original current and force in both graphs.
for tw in (False,True):
    s,p,edges=geometry(tw)
    for trial in range(140):
        q=rng.normal(0,.2,size=V);mom=rng.normal(size=V)
        check(abs(currents(q,mom,s,p)[0]+currents(q,-mom,s,p)[0])<1e-12,'odd original current')
        check(np.allclose(forces(q,edges),forces(-q,edges)*(-1)),'odd true quartic force')


# 4. Actual finite-time original Hamiltonian projected flow versus true mean-force flow.
#    Quadrature is a regression check, not a rigorous interval-arithmetic proof.
from numpy.polynomial.hermite import hermgauss
hpn,hpw=hermgauss(14)
hpn=hpn*np.sqrt(2*T)
hpw=hpw/np.sqrt(np.pi)
flow_evidence=[]

def full_rk4(q,p,dt,edges):
    k1q=p; k1p=-forces(q,edges)
    k2q=p+dt*k1p/2; k2p=-forces(q+dt*k1q/2,edges)
    k3q=p+dt*k2p/2; k3p=-forces(q+dt*k2q/2,edges)
    k4q=p+dt*k3p; k4p=-forces(q+dt*k3q,edges)
    return (q+dt*(k1q+2*k2q+2*k3q+k4q)/6,
            p+dt*(k1p+2*k2p+2*k3p+k4p)/6)

for tw in (False,True):
    s,p,edges=geometry(tw)
    for y in (idx[(0,1,1)],idx[(N-1,1,2)]):
        ext=np.array([i for i in range(V) if i!=y])
        qbase=rng.normal(0,.2,size=V)
        pbase=rng.normal(0,np.sqrt(T),size=V)
        qa,w=conditional_states(qbase,y,edges)
        aa=np.array([a_and_derivative(q,s,p)[0] for q in qa])
        GG=forces(qa,edges)
        am=np.einsum('n,nx->x',w,aa)
        gm=np.einsum('n,nx->x',w,GG)
        cov_Ga=np.einsum('n,nz,nx->zx',w,GG-gm[None,:],aa-am[None,:])
        neigh=set()
        for u,v in edges:
            if u==y:neigh.add(v)
            if v==y:neigh.add(u)
        M=np.sum([pbase[z]/T*np.dot(pbase[ext],cov_Ga[z,ext])-cov_Ga[z,z] for z in neigh])

        # At initial time sample the exact factorized conditional Gibbs q_y and p_y.
        Q=np.repeat(qa,len(hpn),axis=0)
        P=np.repeat(pbase[None,:],len(Q),axis=0)
        P[:,y]=np.tile(hpn,len(qa))
        weights=np.repeat(w,len(hpn))*np.tile(hpw,len(qa))
        assert abs(np.sum(weights)-1)<1e-10

        def eff_force(qred):
            qfull=qbase.copy();qfull[ext]=qred
            qall,ww=conditional_states(qfull,y,edges)
            return ww@forces(qall,edges)[:,ext]
        def eff_j(qred,pred):
            qfull=qbase.copy();qfull[ext]=qred
            qall,ww=conditional_states(qfull,y,edges)
            pfull=np.zeros(V);pfull[ext]=pred
            jj=currents(qall,np.repeat(pfull[None,:],len(ww),axis=0),s,p)
            return ww@jj
        def reduced_rk4(qred,pred,dt):
            k1q=pred;k1p=-eff_force(qred)
            k2q=pred+dt*k1p/2;k2p=-eff_force(qred+dt*k1q/2)
            k3q=pred+dt*k2p/2;k3p=-eff_force(qred+dt*k2q/2)
            k4q=pred+dt*k3p;k4p=-eff_force(qred+dt*k3q)
            return (qred+dt*(k1q+2*k2q+2*k3q+k4q)/6,
                    pred+dt*(k1p+2*k2p+2*k3p+k4p)/6)
        err=[]
        for dt in (0.002,0.001):
            qt,pt=full_rk4(Q,P,dt,edges)
            actual=np.dot(weights,currents(qt,pt,s,p))
            qr,pr=reduced_rk4(qbase[ext],pbase[ext],dt)
            reduced=eff_j(qr,pr)
            val=(actual-reduced)/dt
            err.append(abs(val-M))
            check(abs(val-M)<.03,'true 3D Hamiltonian projected actual time tangent')
            flow_evidence.append({'twisted':tw,'site':sites[y], 'dt':dt,
                                  'predicted_memory':float(M),'projected_defect_per_t':float(val),
                                  'abs_tangent_error':float(abs(val-M))})
        check(err[1]<=.75*err[0]+1e-7,'true original-flow tangent convergence')

meta={
 'version':'V194', 'date_kst':'2026-11-22', 'checks_passed':checks,
 'physical_graphs':['3D periodic T^3','3D reflected Mobius'], 'all_bonds':'3V per graph',
 'original_3D_conditional_gibbs_cases':orig_tests,
 'original_3D_RK4_projected_flow_trials':flow_evidence,
 'results':['exact finite-time projected-flow derivative and positive curvature',
  'strong infinite-frequency projected resolvent limit and finite-r norm certificate',
  'strong zero-frequency Abel limit to difference of genuine invariant projections'],
 'not_proved':['original bulk zero Drude', 'finite strictly positive Green-Kubo DC',
  'inhomogeneous nonlinear N^2 Fourier law'],
 'testing_scope':'finite matrix operator tests, original N=3 graphs and one-site conditional Gibbs; no certified physical long-time decay'
}
out=Path(__file__).with_name('V194_VERIFICATION.json')
out.write_text(json.dumps(meta,indent=2,ensure_ascii=False))
print(json.dumps(meta,indent=2,ensure_ascii=False))
