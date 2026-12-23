"""Actual fixed-point iteration for coupled reduced transverse-wave / 3D ray-heat model.
No full vector Maxwell nor rigorous coupled uniqueness is asserted."""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.fft import fft2,ifft2,fftfreq,dctn,idctn
import r05_solver as s
import r03_solver as r
N=96; span=.064; dx=span/N; x=(np.arange(N)-N//2+.5)*dx; ii=np.where(abs(x)<s.A/2)[0]; n=len(ii); nz=n//2; dz=r.L/nz; V=dx*dx*dz; ix=np.ix_(ii,ii); rr=x[:,None]**2+x[None,:]**2; zR=np.pi*s.W**2/r.LAM; foc=(zR*zR+(s.D/2)**2)/s.D; lens=np.exp(-1j*np.pi*rr/(r.LAM*foc));ff=fftfreq(N,dx);k0=2*np.pi/r.LAM;kp=(2*np.pi)**2*(ff[:,None]**2+ff[None,:]**2);H=np.exp(-1j*kp/(np.sqrt(k0*k0-kp)+k0)*s.D/2)
def power(E):return float(np.sum(abs(E)**2)*dx*dx)
def prop(E):return ifft2(H*fft2(E))
def U(E):return prop(lens*prop(E))
g=np.exp(-rr/s.W**2);g/=math.sqrt(power(g));phase=np.exp(-1j*np.angle(np.sum(g.conj()*U(g))*dx*dx));ret=math.sqrt((1-s.C)*(1-r.M));drive=math.sqrt(s.C*s.PIN)*g
# Include an exact constant-T column flow in each axial cell. Optical state is a
# scalar envelope in a finite periodic box; no diffraction within slab.
def screen(E,T,ledger=False):
    J=abs(E[ix])**2;I=J.copy();rs=[];bs=[]
    for z in range(nz):
        J,R,B=r.propagate(J,T[:,:,z],dz)
        if ledger:rs.append(R*dx*dx);bs.append(B*dx*dx)
    out=np.zeros_like(E);out[ix]=E[ix]*np.sqrt(np.divide(J,I,out=np.ones_like(I),where=I>0))
    return (out,np.stack(rs,axis=2),np.stack(bs,axis=2)) if ledger else out

def F(E,T):return ret*phase*U(screen(E,T))+drive

def optical(E,T):
    for i in range(2600):
        En=F(E,T);err=math.sqrt(power(En-E));E=En
        if err<2e-8:break
    assert err<2e-8
    return E,i+1

def thermal(E,guess):
    P=power(E);f=abs(E[ix])**2/P;area=np.full(f.shape,dx*dx);old=r.shape;r.shape=lambda a,w,n,mode='cell':(f,area)
    try:return r.three_d(s.A,s.W,P,n,nz,guess)
    finally:r.shape=old

def main():
    start=time.time();root=json.loads(Path('r05_roots.json').read_text())[0]['root_K'];q,E,_,_=s.cavity(N,root);_,T=thermal(E,root);history=[]
    for j in range(20):
        E,it=optical(E,T);q,Tn=thermal(E,float(T.mean()));delta=float(np.max(abs(Tn-T)));history.append(dict(outer=j+1,inner_optical=it,Tmean_K=float(Tn.mean()),P_W=power(E),delta_K=delta));print(history[-1],flush=True);T=Tn
        if delta<1e-7:break
    # Joint residual of both equations at same E,T.
    optres=math.sqrt(power(F(E,T)-E));out,Ra,Ba=screen(E,T,True);warm=phase*math.sqrt(1-r.M)*U(out);refl=math.sqrt(1-s.C)*math.sqrt(s.PIN)*g-math.sqrt(s.C)*warm
    faces=np.zeros_like(T);faces[0,:,:]+=dx*dz;faces[-1,:,:]+=dx*dz;faces[:,0,:]+=dx*dz;faces[:,-1,:]+=dx*dz;faces[:,:,0]+=dx*dx;faces[:,:,-1]+=dx*dx;S=faces.sum();heat=faces*(r.load/S+r.G/S*(r.Th-T)+r.eps*r.sigma*(r.Th**4-T**4));eig=r.KAP*V*(4*np.sin(np.pi*np.arange(n)/(2*n))[:,None,None]**2/dx**2+4*np.sin(np.pi*np.arange(n)/(2*n))[None,:,None]**2/dx**2+4*np.sin(np.pi*np.arange(nz)/(2*nz))[None,None,:]**2/dz**2);res=heat-r.GOPT*Ra+Ba-idctn(dctn(T,type=2,norm='ortho')*eig,type=2,norm='ortho')
    clip=power(E)-power(E[ix]);mirror=r.M*power(out);reflection=power(refl);active=float(Ra.sum());bg=float(Ba.sum());ledger=abs(s.PIN-active-bg-clip-mirror-reflection);q=dict(N=N,thermal_shape=list(T.shape),Tmean_K=float(T.mean()),Tmin_K=float(T.min()),Tmax_K=float(T.max()),circulation_W=power(E),input_W=s.PIN,active_W=active,background_W=bg,clip_W=clip,mirror_W=mirror,reflected_W=reflection,optical_residual_sqrtW=optres,thermal_max_residual_W=float(np.max(abs(res))),thermal_sum_residual_W=float(abs(res.sum())),ledger_residual_W=ledger,heat_W=float(heat.sum()),history=history,elapsed_s=time.time()-start,scope='coupled finite-dimensional scalar angular spectrum, ray absorption and finite-volume heat benchmark; floating point residual only')
    Path('r05_coupled.json').write_text(json.dumps(q,indent=2)+'\n');np.savez_compressed('r05_coupled_field.npz',E=E,T=T);print(q,flush=True)
if __name__=='__main__':main()
