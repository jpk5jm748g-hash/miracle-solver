"""Reproduce all figures and diagnostics; Python 3, NumPy, SciPy, Matplotlib.
Dimensionless m=1, hbar=c=1. No fitted terms or experimental data.
"""
from pathlib import Path
import json, numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def sauter_exact(k,pt,E,tau,q=1.):
    a=q*E*tau; wi=np.sqrt(1+pt**2+(k-a)**2); wo=np.sqrt(1+pt**2+(k+a)**2)
    # product-of-sinh form of the cosh difference, for numerical stability
    x=np.pi*tau*(2*a+wo-wi)/2; y=np.pi*tau*(2*a-wo+wi)/2
    return np.sinh(x)*np.sinh(y)/(np.sinh(np.pi*tau*wi)*np.sinh(np.pi*tau*wo))

def pulse(E,tau):
    k=np.linspace(-5,5,101); pt=0.4; eps=np.sqrt(1+pt*pt)
    tmax=12*tau
    def rhs(t,Y):
        f,u,v=Y.reshape(3,-1); p=k+E*tau*np.tanh(t/tau); w=np.hypot(eps,p)
        W=E/np.cosh(t/tau)**2*eps/w**2
        return np.array([W*u/2,W*(1-2*f)-2*w*v,2*w*u]).ravel()
    sol=solve_ivp(rhs,(-tmax,tmax),np.zeros(3*len(k)),rtol=2e-10,atol=2e-12,method='DOP853')
    assert sol.success
    f,u,v=sol.y[:,-1].reshape(3,-1); ex=sauter_exact(k,pt,E,tau)
    return k,f,ex,{'qE':E,'tau':tau,'gamma':1/(E*tau),'p_perp':pt,'max_abs_error':float(np.max(abs(f-ex))), 'bloch_residual':float(np.max(abs((1-2*f)**2+u*u+v*v-1))), 'min_f':float(f.min()), 'max_f':float(f.max())}

def hom(N,a,dt,T=8,q=.3,twist=0):
    # Uniform 3+1 Wilson-Dirac modes on T^3; both Clifford sectors.
    ks=2*np.pi*(np.arange(N)-N//2+twist)/(N*a)
    x,y,z=np.meshgrid(ks,ks,ks,indexing='ij'); x,y,z=x.ravel(),y.ravel(),z.ravel()
    per=np.hypot(np.sin(a*x),np.sin(a*y))/a
    M0=1+(2-np.cos(a*x)-np.cos(a*y))/a; vol=(N*a)**3
    def d(A):
        th=a*(z-q*A); c=np.cos(th); s=np.sin(th)
        return np.stack((s/a,per,M0+(1-c)/a),axis=-1),np.stack((-q*c,np.zeros_like(c),-q*s),axis=-1)
    D,_=d(0.); s0=-D/np.linalg.norm(D,axis=-1)[:,None]
    S=np.stack((s0,s0)); A=0.; E=1/q
    e0=E*E/2+np.sum(D*(S[0]+S[1]))/vol
    def rhs(A,E,S):
        D,DA=d(A); J=-np.sum(DA*(S[0]+S[1]))/vol
        C=2*np.cross(D,S); C[1]*=-1
        return -E,-J,C
    def measure(t,A,E,S):
        D,_=d(A); w=np.linalg.norm(D,axis=-1); ss=S[0]+S[1]
        energy=E*E/2+np.sum(D*ss)/vol
        density=np.sum(1+np.sum(D*ss,axis=-1)/(2*w))/vol
        return t,A,E,density,energy-e0,float(np.max(abs(np.sum(S*S,axis=-1)-1)))
    rows=[measure(0,A,E,S)]; steps=round(T/dt); dt=T/steps
    for n in range(steps):
        p=rhs(A,E,S); b=rhs(A+dt*p[0]/2,E+dt*p[1]/2,S+dt*p[2]/2); c=rhs(A+dt*b[0]/2,E+dt*b[1]/2,S+dt*b[2]/2); d4=rhs(A+dt*c[0],E+dt*c[1],S+dt*c[2]); A+=dt*(p[0]+2*b[0]+2*c[0]+d4[0])/6; E+=dt*(p[1]+2*b[1]+2*c[1]+d4[1])/6; S+=dt*(p[2]+2*b[2]+2*c[2]+d4[2])/6
        if (n+1)%max(1,round(.1/dt))==0 or n+1==steps: rows.append(measure((n+1)*dt,A,E,S))
    r=np.array(rows); out={'N':N,'a':a,'L':N*a,'dt':dt,'twist':twist,'final_E':float(E),'final_instantaneous_pair_density':float(r[-1,3]),'max_abs_energy_density_drift':float(np.max(abs(r[:,4]))),'max_bloch_residual':float(np.max(r[:,5])),'initial_field_energy_density':float((1/q)**2/2)}
    return r,out

# Genuine space-time varying 1+1 external pulse on Wilson ring; local Ward test.
alpha=np.array([[0,1],[1,0]],complex); beta=np.diag([1.,-1.]).astype(complex)
def ring(N,a,dt,twist=0,T=8.,q=1.):
    hop=(-1j*alpha-beta)/(2*a); x=(np.arange(N)+.5)*a; L=N*a
    shape=np.exp(-(np.minimum(x,L-x)/(L/7))**2); shape-=shape.mean()
    def ham(A):
        H=np.kron(np.eye(N),(1+1/a)*beta); U=np.exp(-1j*q*a*A); U[-1]*=(-1)**twist
        for n in range(N):
            j=(n+1)%N; H[2*n:2*n+2,2*j:2*j+2]+=hop*U[n]; H[2*j:2*j+2,2*n:2*n+2]+=(hop*U[n]).conj().T
        return H,U
    H0,_=ham(np.zeros(N)); ev,V=eigh(H0); occ=V[:,ev<0]; pos=V[:,ev>0]; P0=occ@occ.conj().T; P=P0.copy(); maxward=0.; maxgauge=0.; maxproj=0.
    # A=0 at both endpoints, external source supplies work.
    steps=round(T/dt); dt=T/steps
    chi=.2*np.sin(2*np.pi*np.arange(N)/N); G=np.repeat(np.exp(1j*q*chi),2)
    work=0.
    for n in range(steps):
        t=(n+.5)*dt; A=1.5*np.sin(np.pi*t/T)**2*shape; H,U=ham(A)
        E=-1.5*np.pi/T*np.sin(2*np.pi*t/T)*shape
        B=expm(-1j*H*dt/2); Pmid=B@P@B.conj().T
        pdot=-1j*(H@Pmid-Pmid@H); rhodot=q/a*np.array([np.trace(pdot[2*i:2*i+2,2*i:2*i+2]).real for i in range(N)])
        J=np.array([-2*q*np.imag(np.trace(hop*U[i]@Pmid[2*((i+1)%N):2*((i+1)%N)+2,2*i:2*i+2])) for i in range(N)])
        maxward=max(maxward,float(np.max(abs(rhodot+(J-np.roll(J,1))/a))))
        if n==steps//2:
            Hg,_=ham(A+(np.roll(chi,-1)-chi)/a); maxgauge=float(np.max(abs(Hg-G[:,None]*H*G.conj()[None,:])))
        P=B@Pmid@B.conj().T; work+=a*np.dot(J,E)*dt
    pairs=float(np.trace(pos.conj().T@P@pos).real); maxproj=float(np.max(abs(P@P-P)))
    return {'N':N,'a':a,'dt':dt,'twist':twist,'pairs':pairs,'local_continuity_residual':maxward,'gauge_covariance_residual':maxgauge,'projector_residual':maxproj,'matter_energy_gain':float(np.trace(H0@(P-P0)).real),'integrated_work':float(work)}


def spatial3(dt,N=3,a=.65,T=2.,q=.3):
    # Full 3D, nonuniform, self-consistent Maxwell-Wilson system, zero flux sector.
    sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); ident=np.eye(2)
    al=np.array([np.kron(sx,t) for t in (sx,sy,sz)]); be=np.kron(sz,ident)
    hops=(-1j*al-be)/(2*a); M=N**3; sites=np.arange(M).reshape(N,N,N)
    src=np.repeat(np.arange(M),3); dirs=np.tile(np.arange(3),M)
    dst=np.stack([np.roll(sites,-1,axis=i).ravel() for i in range(3)],axis=1).ravel()
    I=4*src[:,None,None]+np.arange(4)[None,:,None]; K=4*dst[:,None,None]+np.arange(4)[None,None,:]
    base=np.kron(np.eye(M),(1+3/a)*be); ht=hops[dirs]
    def ham(A):
        link=ht*np.exp(-1j*q*a*A.ravel())[:,None,None]
        H=base.copy(); H[I,K]=link; H[K,I]=link.conj(); return H,link
    def curl(F,back=False):
        def d(f,i): return (f-np.roll(f,1,axis=i))/a if back else (np.roll(f,-1,axis=i)-f)/a
        return np.stack((d(F[...,2],1)-d(F[...,1],2),d(F[...,0],2)-d(F[...,2],0),d(F[...,1],0)-d(F[...,0],1)),axis=-1)
    def div(F): return sum((F[...,i]-np.roll(F[...,i],1,axis=i))/a for i in range(3))
    def rho(P): return q/a**3*(np.diag(P).real.reshape(M,4).sum(1).reshape(N,N,N)-2)
    def rhs(A,E,P):
        H,link=ham(A); HP=H@P; dP=-1j*(HP-HP.conj().T)
        J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
        return -E,curl(curl(A),True)-J,dP
    A=np.zeros((N,N,N,3)); E=A.copy(); E[...,2]=(1+.3*np.cos(2*np.pi*np.arange(N)/N))[:,None,None]/q
    H0,_=ham(A); ev,V=eigh(H0); P=V[:,ev<0]@V[:,ev<0].conj().T
    vol=(N*a)**3
    def energy(A,E,P):
        H,_=ham(A); return (a**3/2*np.sum(E*E+curl(A)**2)+np.sum(H*P.T).real)/vol
    en0=energy(A,E,P); emax=0.; gauss=0.; ward=0.; proj=0.; hcov=0.
    steps=round(T/dt); dt=T/steps
    for i in range(steps):
        Y=(A,E,P); k1=rhs(*Y); k2=rhs(*[v+dt*k/2 for v,k in zip(Y,k1)]); k3=rhs(*[v+dt*k/2 for v,k in zip(Y,k2)]); k4=rhs(*[v+dt*k for v,k in zip(Y,k3)])
        A,E,P=[v+dt*(b+2*c+2*d+f)/6 for v,b,c,d,f in zip(Y,k1,k2,k3,k4)]
        emax=max(emax,abs(energy(A,E,P)-en0)); gauss=max(gauss,np.max(abs(div(E)-rho(P))))
        if i%max(1,steps//10)==0 or i==steps-1:
            H,link=ham(A); J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
            HP=H@P; dP=-1j*(HP-HP.conj().T); drho=q/a**3*np.diag(dP).real.reshape(M,4).sum(1).reshape(N,N,N)
            ward=max(ward,np.max(abs(drho+div(J)))); proj=max(proj,np.max(abs(P@P-P)))
    B=curl(A); H,_=ham(A); ev,V=eigh(H); pos=V[:,ev>0]; n=float(np.trace(pos.conj().T@P@pos).real/vol)
    return {'N':N,'a':a,'dt':dt,'T':T,'max_energy_density_drift':float(emax),'max_gauss_residual':float(gauss),'max_continuity_residual':float(ward),'max_projector_residual':float(proj),'final_magnetic_energy_density':float(np.mean(np.sum(B*B,axis=-1))/2),'final_instantaneous_positive_band_density':n}

def main():
    result={}; fig,ax=plt.subplots(figsize=(6.3,3.5)); result['sauter']=[]
    for E,tau in [(0.5,4.),(.5,1.),(.5,.25)]:
        k,f,ex,r=pulse(E,tau); result['sauter'].append(r); ax.plot(k,ex,label=f'gamma={r["gamma"]:g}'); ax.plot(k[::8],f[::8],'o',ms=3,mfc='none',color=ax.lines[-1].get_color())
    ax.set(xlabel='Canonical longitudinal momentum / m',ylabel='Occupation per spin',title='Sauter pulse: exact curves and kinetic markers'); ax.legend(); fig.tight_layout(); fig.savefig(ROOT/'sauter.pdf'); plt.close(fig)
    result['homogeneous_3d']=[]; fig,ax=plt.subplots(figsize=(6.3,3.5))
    for N,a,dt,tw in [(12,.5,.02,0),(12,.5,.01,0),(12,.5,.005,0),(8,.5,.01,0),(16,.5,.01,0),(16,.375,.01,0),(12,.5,.01,.5)]:
        r,s=hom(N,a,dt,twist=tw); result['homogeneous_3d'].append(s)
        if dt==.01 and tw==0: ax.plot(r[:,0],r[:,2],label=f'N={N}, a={a:g}')
        if N==12 and dt==.005: np.savetxt(ROOT/'backreaction.csv',r,delimiter=',',header='t,A,E,pair_density,energy_density_drift,bloch_residual',comments='')
    ax.set(xlabel='Time (1/m)',ylabel='Electric field (natural units)',title='Self-consistent 3+1 Wilson mean-field dynamics'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(ROOT/'backreaction.pdf'); plt.close(fig)
    result['inhomogeneous_ring']=[ring(20,.4,dt,tw) for dt,tw in [(.08,0),(.04,0),(.02,0),(.04,1)]]
    result['inhomogeneous_3d_backreaction']=[spatial3(dt) for dt in (.04,.02,.01)]
    # Reproduce weak-field birefringence, SI Schwinger scale and Pauli bound.
    from scipy.constants import alpha as fine, m_e,c,hbar,e
    Ec=m_e*m_e*c**3/(e*hbar); Bc=Ec/c; B=2.5
    result['SI']={'E_critical_V_per_m':Ec,'B_critical_T':Bc,'delta_n_at_2p5_T':fine/(30*np.pi)*(B/Bc)**2,'minimum_pair_energy_J':2*m_e*c*c}
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
