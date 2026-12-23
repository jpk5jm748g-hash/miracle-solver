"""Interval root certificate for all pump boundary powers, renewal states and FV temperatures.
45-digit mpmath interval elementary functions; outward IEEE binary64 matrix operations.
Input floats are treated as exact dyadic constants except the stated decimal q,z.
"""
import numpy as np, math, json, sys, time
from pathlib import Path
from mpmath import iv
from scipy.linalg import inv
import r03_solver as r
import r07_coupled as c
iv.dps=45
I=iv.mpf

def bounds(x):return np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)
def maxsum(a,axis):
    a=np.moveaxis(a,axis,0);s=np.zeros(a.shape[1:])
    for u in a:s=np.nextafter(s+u,np.inf)
    return float(s.max())
def mul(A,L,H):
    """point A times interval matrix [L,H], outward elementary operations."""
    lo=np.zeros((A.shape[0],L.shape[1]));hi=lo.copy()
    for k in range(A.shape[1]):
        a=A[:,k,None];m=np.where(a>=0,L[k,None,:],H[k,None,:]);M=np.where(a>=0,H[k,None,:],L[k,None,:]);lo=np.nextafter(lo+np.nextafter(a*m,-np.inf),-np.inf);hi=np.nextafter(hi+np.nextafter(a*M,np.inf),np.inf)
    return lo,hi
def mul_right(L,H,A):
    l,h=mul(A.T,L.T,H.T);return l.T,h.T

def center(m,field):
    T=field['T'];lo=np.zeros(m.shape[:2]);hi=np.full_like(lo,m.drive/(1-c.ret))
    def run(x,save=False):
        J=x*x/m.area;ps=[J*m.area];rs=[]
        for j in range(m.shape[2]):
            J,R,B=r.propagate(J,T[:,:,j],m.dz);ps.append(J*m.area);rs.append(R*m.area)
        if save:return np.stack(ps,2),np.stack(rs,2)
        return J*m.area
    for _ in range(52):
        x=(lo+hi)/2;res=x-c.ret*np.sqrt(run(x))-m.drive;lo=np.where(res<0,x,lo);hi=np.where(res>=0,x,hi)
    P,R=run((lo+hi)/2,True);from scipy.linalg import lu_solve
    X=lu_solve(m.lu,R.ravel());return np.r_[P.ravel(),X,T.ravel()]

class Cert:
    def __init__(self,m,file):
        self.m=m;self.shape=m.shape;self.nz=m.shape[2];self.n=m.nc;self.np=m.shape[0]*m.shape[1]*(self.nz+1);self.ny=self.np+self.n;self.dim=self.ny+self.n;raw=np.load(file);self.K=raw['counts'];self.e=raw['escapes'];self.N=int(raw['N']);self.dx,self.dy,self.dz=[I(float(v)) for v in c.tr.L/np.array(self.shape)];self.area=I(m.area);self.dz=I(m.dz);self.S=I(m.S);self.face=[I(float(v)) for v in m.faces.ravel()];self.V=self.dx*self.dy*self.dz
        self.q=I('0.999');self.z=I('0.99');self.f=I(r.Ef)/I(r.Ep);self.qf=self.q*self.f;self.b=I(r.B0);self.is0=I(r.IS0);self.a0=I(r.A0);self.d_k=I(r.d)/I(r.k);self.ret=iv.sqrt((1-I(c.C))*(1-I(r.M)));self.drive=iv.sqrt(I(c.C)*I(c.P)/(self.shape[0]*self.shape[1]));self.xi=I(c.xi);self.extra=I(c.extra);self.kap=I(r.KAP)
    def pids(self,i):
        col,j=divmod(i,self.nz);return col*(self.nz+1)+j,col*(self.nz+1)+j+1
    def eval(self,ctr,radius):
        v=[I(float(x))+I([-radius,radius]) for x in ctr];P=v[:self.np];X=v[self.np:self.ny];T=v[self.ny:];F=[I(0) for _ in ctr];L=np.zeros((self.dim,self.dim));H=L.copy()
        def put(i,j,x):L[i,j],H[i,j]=bounds(x)
        # Pump closure row follows all attenuation rows in first block.
        for col in range(self.np//(self.nz+1)):
            j=col*(self.nz+1);k=j+self.nz;row=self.n+col
            F[row]=iv.sqrt(P[j])-self.ret*iv.sqrt(P[k])-self.drive;put(row,j,1/(2*iv.sqrt(P[j])));put(row,k,-self.ret/(2*iv.sqrt(P[k])))
        esc=sum((I(int(e))/self.N)*x for e,x in zip(self.e,X))*self.qf
        for i in range(self.n):
            p0,p1=self.pids(i);t=T[i];p=1/(1+iv.exp(self.d_k/t));dp=self.d_k/t**2*p*(1-p);a=self.a0*p;ap=self.a0*dp;Is=self.is0/(1+p);Isp=-self.is0*dp/(1+p)**2;h=self.b/(self.area*Is);hp=self.b*dp/(self.area*self.is0);A=a+self.b;u=A+h*P[p0];w=A+h*P[p1];ell=iv.ln(1+h*(P[p0]-P[p1])/w);ell0=h/u;ell1=-h/w;ellt=(P[p0]-P[p1])*(hp*A-ap*h)/(u*w)
            F[i]=iv.ln(P[p0]/P[p1])+a/self.b*ell-A*self.dz;put(i,p0,1/P[p0]+a/self.b*ell0);put(i,p1,-1/P[p1]+a/self.b*ell1);put(i,self.ny+i,ap/self.b*ell+a/self.b*ellt-ap*self.dz)
            coef=a*Is*self.area/self.b;cp=(ap*Is+a*Isp)*self.area/self.b;R=coef*ell
            row=self.np+i;ht=self.ny+i;KX=I(0)
            for j in range(self.n):
                kij=I(int(self.K[i,j]))/self.N;KX+=kij*X[j];put(row,self.np+j,int(i==j)-self.q*self.z*kij);put(ht,self.np+j,-self.qf*(int(i==j)-kij)+self.face[i]/self.S*self.xi*self.qf*I(int(self.e[j]))/self.N)
            F[row]=X[i]-R-self.q*self.z*KX;put(row,p0,-coef*ell0);put(row,p1,-coef*ell1);put(row,self.ny+i,-cp*ell-coef*ellt)
            face=self.face[i];heat=face*((I(r.load)+self.extra+self.xi*esc)/self.S+I(r.G)/self.S*(I(r.Th)-t)+I(r.eps)*I(r.sigma)*(I(r.Th)**4-t**4));F[ht]=heat+P[p0]-P[p1]-self.qf*(X[i]-KX);put(ht,p0,I(1));put(ht,p1,I(-1));diag=-face*(I(r.G)/self.S+4*I(r.eps)*I(r.sigma)*t**3)
            xyz=np.array(np.unravel_index(i,self.shape));
            for axis,d in enumerate([self.dx,self.dy,self.dz]):
                g=self.kap*self.V/d**2
                for sign in [-1,1]:
                    vxyz=xyz.copy();vxyz[axis]+=sign
                    if 0<=vxyz[axis]<self.shape[axis]:
                        j=np.ravel_multi_index(vxyz,self.shape);F[ht]+=g*(T[j]-t);diag-=g;put(ht,self.ny+j,g)
            put(ht,self.ny+i,diag)
        fl,fh=np.array([bounds(x) for x in F]).T;return fl[:,None],fh[:,None],L,H

def test(file):
    m=c.Model(file);f=np.load(file.replace('kernel','field'));ctr=center(m,f);cc=Cert(m,file);rad=3e-9
    for _ in range(2):
        fl,fh,jl,jh=cc.eval(ctr,0.);ctr-=np.linalg.solve((jl+jh)/2,((fl+fh)/2).ravel())
    f0l,f0h,J0l,J0h=cc.eval(ctr,0.);_,_,Jl,Jh=cc.eval(ctr,rad);A=inv((J0l+J0h)/2);al,ah=mul(A,Jl,Jh);eye=np.eye(cc.dim);dl=np.nextafter(eye-ah,-np.inf);dh=np.nextafter(eye-al,np.inf);rho=maxsum(np.maximum(abs(dl),abs(dh)),1);vl,vh=mul(A,f0l,f0h);correction=float(np.max(np.maximum(abs(vl),abs(vh))));ok=np.nextafter(correction+np.nextafter(rho*rad,np.inf),np.inf)<rad;print(file,'root',rho,correction,ok,flush=True)
    # Quasistatic thermal Jacobian Schur complement, with entrywise inverse error.
    ny=cc.ny;Ay=inv((J0l[:ny,:ny]+J0h[:ny,:ny])/2);yl,yh=mul(Ay,Jl[:ny,:ny],Jh[:ny,:ny]);eye=np.eye(ny);rho_y=maxsum(np.maximum(abs(np.nextafter(eye-yh,-np.inf)),abs(np.nextafter(eye-yl,np.inf))),1)
    D0=-Ay@((J0l[:ny,ny:]+J0h[:ny,ny:])/2)
    p_l,p_h=mul_right(Jl[:ny,:ny],Jh[:ny,:ny],D0);p_l=np.nextafter(p_l+Jl[:ny,ny:],-np.inf);p_h=np.nextafter(p_h+Jh[:ny,ny:],np.inf);d_l,d_h=mul(Ay,p_l,p_h)
    if rho_y>=1:raise RuntimeError('fast Jacobian inverse not certified')
    derr=np.nextafter(np.max(np.maximum(abs(d_l),abs(d_h)),axis=0)/np.nextafter(1-rho_y,-np.inf),np.inf)
    sl,sh=mul_right(Jl[ny:,:ny],Jh[ny:,:ny],D0);normrows=np.zeros(cc.n)
    for a in np.maximum(abs(Jl[ny:,:ny]),abs(Jh[ny:,:ny])).T:normrows=np.nextafter(normrows+a,np.inf)
    E=np.nextafter(normrows[:,None]*derr[None,:],np.inf);sl=np.nextafter(np.nextafter(sl+Jl[ny:,ny:],-np.inf)-E,-np.inf);sh=np.nextafter(np.nextafter(sh+Jh[ny:,ny:],np.inf)+E,np.inf)
    mm=np.maximum(abs(sl),abs(sh));np.fill_diagonal(mm,np.diag(sh));mu1=maxsum(mm,0);mui=maxsum(mm,1);print('quasistatic',rho_y,mu1,mui,flush=True)
    np.savez_compressed(file.replace('kernel','root_center'),center=ctr,radius=rad,preconditioner=A,thermal_lower=sl,thermal_upper=sh)
    return dict(file=file,dimension=cc.dim,box_radius=rad,root_contraction_upper=rho,center_correction_upper=correction,root_certified=bool(ok),mean_K=float(ctr[ny:].mean()),mean_box_K=[float(ctr[ny:].mean()-rad),float(ctr[ny:].mean()+rad)],fast_jacobian_inverse_defect_upper=rho_y,quasistatic_heat_log_norm_l1_upper_W_K=mu1,quasistatic_heat_log_norm_linf_upper_W_K=mui,quasistatic_stable=bool(ok and min(mu1,mui)<0),scope='finite empirical kernel, steady scalar ideal image relay, exact per-cell attenuation; equal positive heat capacities at equilibrium; not time-dependent photon or full Maxwell dynamics')
if __name__=='__main__':
    out=[test(f'r07_kernel_6_a{a}.npz') for a in [1,10,50]];Path('r07_root_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
