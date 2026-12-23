"""Rotationally reduced vector volume collocation; diagnostic, NOT a continuum enclosure."""
import numpy as np, scipy, json, platform
from scipy.linalg import solve
from scipy.special import jv
from numpy.polynomial.legendre import leggauss
from pathlib import Path
D=Path(__file__).resolve().parent
N=32; R=.25; a=.05; Re=1.25; delta=.01
alpha0=.6582119569*.8/(14*8.45**2)
def form(q):
    x,w=leggauss(64); r=(x+1)*delta/2
    f=r*r*np.exp(-r*r/(2*(delta/3)**2)-1/(1-(r/delta)**2))
    return np.dot(w*f,np.sinc(q*r/np.pi))/np.dot(w,f)
def dyad(d,q):
    r=np.linalg.norm(d,axis=-1); r=np.where(r==0,1,r); z=q*r
    A=q*q*(1+1j/z-1/z**2); B=q*q*(-1-3j/z+3/z**2)
    return np.exp(1j*z)[...,None,None]/(4*np.pi*r[...,None,None])*(A[...,None,None]*np.eye(3)+B[...,None,None]*d[..., :,None]*d[...,None,:]/r[...,None,None]**2)
def geometry(n):
    step=2*a/n; u=-a+(np.arange(n)+.5)*step
    U,Z=np.meshgrid(u,u,indexing='ij'); sel=U*U+Z*Z<a*a
    rho=R+U[sel]; z=Z[sel]; M=32*max(2,round(2*np.pi*R/step/32)); ph=np.arange(M)*2*np.pi/M
    rot=np.zeros((M,3,3)); rot[:,0,0]=rot[:,1,1]=np.cos(ph);rot[:,1,0]=np.sin(ph);rot[:,0,1]=-np.sin(ph);rot[:,2,2]=1
    mer=np.stack((rho,np.zeros(len(rho)),z),axis=1)
    pos=np.einsum('lab,jb->jla',rot,mer); vol=step**2*rho*2*np.pi/M
    return mer,pos,vol,rot,ph,step

def run(n,q,mode,na=24,nphi=96):
    mer,pos,vol,rot,ph,step=geometry(n); J,M,_=pos.shape; H=form(q)
    chiinv=-(q*q+1j*(.6582119569/(14*.8))*q)*(.8/8.45)**2
    dis=mer[:,None,None,:]-pos[None,:,:,:]
    K=dyad(dis,q)*vol[None,:,None,None,None]
    for j in range(J):
        aa=np.array([step/2,mer[j,0]*np.pi/M,step/2]); rr=np.linalg.norm(aa)
        de=np.array([2/np.pi*np.arctan(np.prod(np.delete(aa,i))/(aa[i]*rr)) for i in range(3)])
        rv=(3*vol[j]/(4*np.pi))**(1/3)
        K[j,j,0]=np.diag(-de+q*q*rv*rv/3+1j*q**3*vol[j]/(6*np.pi))
    K=np.einsum('ijlab,lbc->ijlac',K,rot,optimize=True)
    Kh=np.fft.ifft(K,axis=2)*M;del K,dis
    theta=np.arange(N)*2*np.pi/N; sites=Re*np.stack((np.cos(theta),np.sin(theta),np.zeros(N)),axis=1)
    c=((-1.)**np.arange(N) if mode==16 else np.ones(N))/np.sqrt(N)
    inc=H*np.einsum('jlsa,s->jla',dyad(pos[:,:,None,:]-sites[None,None,:,:],q)[...,2],c)
    inc_cyl=np.einsum('lab,jla->jlb',rot,inc); Sh=np.fft.fft(inc_cyl,axis=1)/M
    Ph=np.zeros_like(Sh); res=0.
    for m in range(mode,M,N):
        A=chiinv*np.eye(3*J)-Kh[:,:,m].transpose(0,2,1,3).reshape(3*J,3*J)
        b=Sh[:,m].reshape(-1); p=solve(A,b,check_finite=False); Ph[:,m]=p.reshape(J,3)
        res=max(res,float(np.linalg.norm(A@p-b)/max(np.linalg.norm(b),1e-100)))
    P=np.einsum('lab,jlb->jla',rot,np.fft.ifft(Ph,axis=1)*M)
    alpha=alpha0*q; Dabs=6*np.pi*alpha*np.sum(vol[:,None]*np.sum(abs(P)**2,axis=-1))
    # Bessel alias evaluation avoids catastrophic cancellation of dark far-field sums.
    # For e^{i m phi_l} on M angular samples, use angular orders m+kM.
    def radiate(lo,hi):
        u,w=leggauss(na); u=lo+(hi-lo)*(u+1)/2; w=w*(hi-lo)/2
        ang=np.arange(nphi)*2*np.pi/nphi; st=np.sqrt(1-u*u)
        dirs=np.stack((st[:,None]*np.cos(ang)[None,:],st[:,None]*np.sin(ang)[None,:],np.broadcast_to(u[:,None],(na,nphi))),axis=-1)
        def angular(m,period,z):
            out=np.zeros(z.shape+(nphi,),complex)
            for ell in [m+k*period for k in range(-2,2)]:
                out+=((-1j)**(ell%4))*jv(ell,z)[...,None]*np.exp(1j*ell*ang)
            return out
        F=np.zeros((na,nphi,3),complex); F[...,2]=H*np.sqrt(N)*angular(mode,N,q*Re*st)
        z=q*st[:,None]*mer[None,:,0]; factor=np.exp(-1j*q*u[:,None]*mer[None,:,2])*vol[None,:]*M
        lp=np.zeros((na,nphi),complex); lm=lp.copy(); lz=lp.copy()
        for m in range(mode,M,N):
            phm=Ph[:,m,:]
            for shift,comp,arr in ((1,phm[:,0]+1j*phm[:,1],lp),(-1,phm[:,0]-1j*phm[:,1],lm),(0,phm[:,2],lz)):
                arr+=np.einsum('ujp,uj,j->up',angular(m+shift,M,z),factor,comp,optimize=True)
        L=np.stack(((lp+lm)/2,(lp-lm)/(2j),lz),axis=-1)
        F-=dirs*np.sum(dirs*F,axis=-1)[...,None]; L-=dirs*np.sum(dirs*L,axis=-1)[...,None]
        return 3*q**3/(8*np.pi)*2*np.pi/nphi*np.array([np.dot(w,np.sum(abs(v)**2,axis=(1,2))) for v in (F+L,F,L)])
    rad,free,scat=radiate(-1,1)
    # two opposing cones of NA=sqrt(3)/2, outside |cos(theta)|<.5
    collect=2*radiate(.5,1)[0]
    ext=-6*np.pi*np.imag(np.sum(vol[:,None,None]*P.conj()*inc)); e=np.sum(vol[:,None,None]*inc*P)
    decay_work=free+6*np.pi*e.imag
    return dict(n=n,M=M,meridional_cells=J,cells=J*M,q=q,mode=mode,volume=float(M*sum(vol)),R=float(rad),D=float(Dabs),total=float(rad+Dabs),beta=float(rad/(rad+Dabs)),beta_cones=float(collect/(rad+Dabs)),vacuum=float(free),scattered=float(scat),shift_scatter_on_shell_Gamma0=float(-3*np.pi*e.real),extinction=float(ext),energy_residual=float(abs(ext-Dabs-scat)),source_work_residual=float(abs(rad+Dabs-decay_work)),linear_rel_res=float(res))
if __name__=='__main__':
    rows=[]
    for n,q in [(4,1),(6,1),(8,1),(10,1),(12,1),(8,.95),(8,1.05),(8,.99),(8,1.01)]:
        for m in (0,16):
            r=run(n,q,m);rows.append(r);print(json.dumps(r),flush=True)
        (D/'r06_wave.json').write_text(json.dumps(dict(note=__doc__,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,rows=rows),indent=2))
