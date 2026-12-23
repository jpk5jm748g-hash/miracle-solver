"""V10 smooth profile fixed physical side length variant of V8 Wilson lattice.
No renormalized continuum or asymptotic pair count.
"""
import numpy as np
from scipy.sparse import coo_matrix
pi=np.pi
def spatial(N,dt,T=.30,a=.8,m=1.,q=.3):
    sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); ident=np.eye(2)
    al=np.array([np.kron(sx,t) for t in (sx,sy,sz)]); be=np.kron(sz,ident); I4=np.eye(4)
    hops=(-1j*al-be)/(2*a); M=N**3; sites=np.arange(M).reshape(N,N,N)
    coords=np.array(np.unravel_index(np.arange(M),(N,N,N))).T
    src=np.repeat(np.arange(M),3); dirs=np.tile(np.arange(3),M)
    dst=np.stack([np.roll(sites,-1,axis=i).ravel() for i in range(3)],axis=1).ravel()
    I=4*src[:,None,None]+np.arange(4)[None,:,None]; K=4*dst[:,None,None]+np.arange(4)[None,None,:]
    I,K=np.broadcast_arrays(I,K)
    oi=4*np.arange(M)[:,None,None]+np.arange(4)[None,:,None]; oj=4*np.arange(M)[:,None,None]+np.arange(4)[None,None,:]; oi,oj=np.broadcast_arrays(oi,oj)
    h0=(m+3/a)*be
    rows=np.r_[oi.ravel(),I.ravel(),K.ravel()]; cols=np.r_[oj.ravel(),K.ravel(),I.ravel()]
    ht=hops[dirs]; base=np.tile(h0.ravel(),M)
    def ham(A):
        link=ht*np.exp(-1j*q*a*A.ravel())[:,None,None]
        H=coo_matrix((np.r_[base,link.ravel(),link.conj().ravel()],(rows,cols)),shape=(4*M,4*M)).tocsr()
        return H,link
    def curl(F,back=False):
        def d(f,i): return (f-np.roll(f,1,axis=i))/a if back else (np.roll(f,-1,axis=i)-f)/a
        return np.stack((d(F[...,2],1)-d(F[...,1],2),d(F[...,0],2)-d(F[...,2],0),d(F[...,1],0)-d(F[...,0],1)),axis=-1)
    def div(F): return sum((F[...,i]-np.roll(F[...,i],1,axis=i))/a for i in range(3))
    def rho(P): return q/a**3*(np.diag(P).real.reshape(M,4).sum(1).reshape(N,N,N)-2)
    def rhs(A,E,P):
        H,link=ham(A); HP=H@P; dP=-1j*(HP-HP.conj().T)
        J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
        return -E,curl(curl(A),True)-J,dP
    # Periodic free Wilson vacuum via Fourier kernel, no repeated dense eigensolve.
    k=2*pi*np.fft.fftfreq(N); ks=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1)
    d=np.sin(ks)/a; mass=m+np.sum(1-np.cos(ks),axis=-1)/a
    Hk=np.einsum('...i,ijk->...jk',d,al)+mass[...,None,None]*be
    om=np.sqrt(np.sum(d*d,axis=-1)+mass*mass)
    pk=.5*(I4-Hk/om[...,None,None]); kernel=np.fft.ifftn(pk,axes=(0,1,2))
    delta=(coords[:,None,:]-coords[None,:,:])%N
    P=kernel[delta[...,0],delta[...,1],delta[...,2]].transpose(0,2,1,3).reshape(4*M,4*M).copy()
    A=np.zeros((N,N,N,3)); G=A.copy(); xyz=2*np.pi*coords.reshape(N,N,N,3)/N
    G[...,2]=np.exp(1.2*np.sum(np.cos(xyz)-1,axis=-1))*np.cos(xyz[...,2]); E=curl(G,True); E*=np.sqrt(2/(a**3*np.sum(E*E))); E0=E.copy()
    assert np.max(abs(div(E)-rho(P)))<1e-10
    def energy(A,E,P):
        _,link=ham(A)
        mat=np.sum(np.tile(h0,(M,1,1))*P[oj,oi]).real+2*np.sum(link*P[K,I]).real
        return a**3/2*np.sum(E*E+curl(A)**2)+mat
    e0=energy(A,E,P); steps=round(T/dt); dt=T/steps; eg=[]; gg=[]; wd=[]; pp=[]; trace=[]
    for _ in range(steps):
        Y=(A,E,P); b=rhs(*Y); d=rhs(*[v+dt*w/2 for v,w in zip(Y,b)]); f=rhs(*[v+dt*w/2 for v,w in zip(Y,d)]); g=rhs(*[v+dt*w for v,w in zip(Y,f)]); A,E,P=[v+dt*(j+2*k+2*l+w)/6 for v,j,k,l,w in zip(Y,b,d,f,g)]
        eg.append(abs(energy(A,E,P)-e0)); gg.append(np.max(abs(div(E)-rho(P)))); trace.append(abs(np.sum(abs(P)**2)-np.trace(P).real)); pp.append(np.max(abs(P-P.conj().T)))
        # Exact vector field local Ward residual (not trajectory accuracy).
        _,link=ham(A); J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
        H,_=ham(A); HP=H@P; drho=q/a**3*np.diag(-1j*(HP-HP.conj().T)).real.reshape(M,4).sum(1).reshape(N,N,N)
        wd.append(np.max(abs(drho+div(J))))
    assert max(gg)<1e-7 and max(wd)<1e-10 and max(eg)<1e-5
    local=np.r_[E[0,0,0],E[1,0,0],E[0,1,0],E[-1,0,0],E[0,-1,0]]
    # Exact free lattice Maxwell propagation for the same transverse initial field.
    omega=2/a*np.sqrt(np.sum(np.sin(ks/2)**2,axis=-1)); Efree=np.fft.ifftn(np.fft.fftn(E0,axes=(0,1,2))*np.cos(omega*T)[...,None],axes=(0,1,2)).real
    em=a**3/2*np.sum(E*E+curl(A)**2)
    H,_=ham(A); vals,vec=np.linalg.eigh(H.toarray()); pos=vec[:,vals>0]; occ=np.sum(pos.conj()*(P@pos),axis=0).real
    assert vals[2*M-1]<0<vals[2*M]
    return dict(N=N,a=a,m=m,q=q,T=T,dt=dt,initial_em=1.,final_em=float(em),relative_sea_energy=float(energy(A,E,P)-e0-em+1),instantaneous_positive_occupation=float(occ.sum()),instantaneous_gap=float(np.min(abs(vals))),backreaction_L2_vs_free=float(np.sqrt(a**3*np.sum((E-Efree)**2))),local_E=local.tolist(),max_Gauss=float(max(gg)),max_Ward=float(max(wd)),max_energy_drift_total=float(max(eg)),max_trace_idempotency_drift=float(max(trace)),max_hermiticity=float(max(pp)))

