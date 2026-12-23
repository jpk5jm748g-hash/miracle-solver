"""Independent analytic-geometry, Fermi-surface, length-gauge Liouville checks.
Output: numerical_checks.csv, zeroT_grid.csv, figure_*.png, report.txt.
All these numerical checks are NON-certified (except zero-T interval via certify.py).
"""
import csv, math
from pathlib import Path
import numpy as np
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).parent
mu=math.sqrt(2)+.002
T=.025

def main_grid(N,tau=80):
    q=np.arange(N)*2*np.pi/N-np.pi
    x,y,z=np.meshgrid(q,q,q,indexing='ij',sparse=True)
    dx=2+np.cos(x);dy=np.sin(x);dz=3+np.cos(y)-np.cos(z)
    en=np.sqrt(dx**2+dy**2+dz**2)
    an=2*np.cos(x)+1
    omega=np.sin(y)*an/(2*en**3)
    dome=an/2*(np.cos(y)/en**3+3*dz*np.sin(y)**2/en**5)
    fp=expit((mu-en)/T); fm=expit((mu+en)/T)
    fpprime=-fp*(1-fp)/T; fmprime=-fm*(1-fm)/T
    ey=-dz*np.sin(y)/en
    Dvol=np.mean((fp-fm)*dome)
    Dsurf=-np.mean((fpprime+fmprime)*ey*omega)
    # Dimensionless Drude integrals: sigma_{aa}=e^2 tau t0/(hbar^2 a0)*Saa.
    ex=(-(2+np.cos(x))*np.sin(x)+np.sin(x)*np.cos(x))/en
    # = -2 sin(x)/E, exact
    Sxx=np.mean(-(fpprime+fmprime)*ex**2)
    Syy=np.mean(-(fpprime+fmprime)*ey**2)
    # gauge-invariant orbital/projector-density-matrix length-gauge kinetic closure:
    # gamma rho_n+(i/hbar)[H,rho_n] = (e/hbar) d_y rho_(n-1)
    # with e=hbar=1. This is a controlled model, NOT the microscopic
    # Gaussian disorder+vertex-corrected Kubo theory.
    nx=np.broadcast_to(dx/en,en.shape)
    ny=np.broadcast_to(dy/en,en.shape)
    nz=np.broadcast_to(dz/en,en.shape)
    # Build vector only when needed to reduce peak RAM.
    nvec=np.stack([nx,ny,nz],axis=-1)
    beta=(fp-fm)/2
    r0=np.stack([beta*nx,beta*ny,beta*nz],axis=-1)
    gamma=1/tau
    def inv_liouv(s):
        dot=np.sum(s*nvec,axis=-1,keepdims=True)
        parallel=dot*nvec
        perpendicular=s-parallel
        return parallel/gamma + (gamma*perpendicular +2*en[...,None]*np.cross(nvec,perpendicular))/(gamma**2+4*en[...,None]**2)
    def deriv_y(r):
        return (np.roll(r,-1,axis=1)-np.roll(r,1,axis=1))/(4*np.pi/N)
    r1=inv_liouv(deriv_y(r0))
    del r0
    r2=inv_liouv(deriv_y(r1))
    jx=-2*np.mean(-np.sin(x)*r2[...,0]+np.cos(x)*r2[...,1])
    return (N,Dvol,Dsurf,jx/tau,jx/tau/Dvol,Sxx,Syy)

def zeroT(N):
    # An EXACT support theorem confines E<=mu to |u|,|v|,|w|<0.1.
    q=np.arange(N)*2*np.pi/N-np.pi
    u=((q+2*np.pi)%(2*np.pi))-np.pi  #? q near pi corresponds u~0; use q+pi mod2pi
    u=(q+np.pi+np.pi)%(2*np.pi)-np.pi
    w=q
    ids=np.where(abs(u)<.1)[0]
    jds=ids.copy(); kds=np.where(abs(w)<.1)[0]
    uu,vv,ww=np.meshgrid(u[ids],u[jds],w[kds],indexing='ij')
    e2=5-4*np.cos(uu)+(3-np.cos(vv)-np.cos(ww))**2
    ee=np.sqrt(e2)
    dz=3-np.cos(vv)-np.cos(ww)
    val=(2*np.cos(uu)-1)/(2*ee**3)*(np.cos(vv)-3*dz*np.sin(vv)**2/e2)
    return N,np.sum(np.where(ee<=mu,val,0))/N**3,int(np.count_nonzero(ee<=mu))

def finite_projector_check():
    k=np.array([.43,-.70,.80])
    def d(k):return np.array([2+np.cos(k[0]),np.sin(k[0]),3+np.cos(k[1])-np.cos(k[2])])
    sx=np.array([[0,1],[1,0]],complex)
    sy=np.array([[0,-1j],[1j,0]],complex)
    sz=np.diag([1,-1]).astype(complex)
    def proj(k):
        v=d(k);n=v/np.linalg.norm(v)
        return (np.eye(2)+n[0]*sx+n[1]*sy+n[2]*sz)/2
    def analytic_omega(k):
        x,y,z=k;E=np.linalg.norm(d(k))
        return np.sin(y)*(2*np.cos(x)+1)/(2*E**3)
    results=[]
    for h in [1e-2,5e-3,1e-3,5e-4]:
        xp=k.copy();xm=k.copy();yp=k.copy();ym=k.copy()
        xp[0]+=h;xm[0]-=h;yp[1]+=h;ym[1]-=h
        Px=(proj(xp)-proj(xm))/(2*h)
        Py=(proj(yp)-proj(ym))/(2*h)
        om=(1j*np.trace(proj(k)@(Px@Py-Py@Px))).real
        gx=(np.trace(Px@Px)/2).real
        # the exact projector metric is 1/2 tr(Px^2)
        results.append((h,om,analytic_omega(k),abs(om-analytic_omega(k)),gx))
    return results

def disorder_check(L=4,seed=111,disorder_strength=.05):
    s_x=np.array([[0,1],[1,0]],complex)
    s_y=np.array([[0,-1j],[1j,0]],complex)
    s_z=np.diag([1,-1]).astype(complex)
    n=L**3;A=np.zeros((2*n,2*n),complex)
    onsite=2*s_x+3*s_z
    hops=[(s_x+1j*s_y)/2,s_z/2,-s_z/2]
    for ix in range(L):
        for iy in range(L):
            for iz in range(L):
                i=(ix*L+iy)*L+iz
                A[2*i:2*i+2,2*i:2*i+2]+=onsite
                for axis,T in enumerate(hops):
                    p=[ix,iy,iz];p[axis]=(p[axis]+1)%L
                    j=(p[0]*L+p[1])*L+p[2]
                    A[2*j:2*j+2,2*i:2*i+2]+=T
                    A[2*i:2*i+2,2*j:2*j+2]+=T.conj().T
    assert np.max(np.abs(A-A.conj().T))<1e-12
    evals=np.linalg.eigvalsh(A)
    minimum=np.min(np.abs(evals))
    assert abs(minimum-np.sqrt(2))<1e-10
    rng=np.random.default_rng(seed)
    w=rng.normal(0,disorder_strength,size=n)
    Av=A+np.diag(np.repeat(w,2))
    mn=np.min(np.abs(np.linalg.eigvalsh(Av)))
    certified_lower=minimum-np.max(np.abs(w))
    assert mn+1e-12>=certified_lower
    return (L,minimum,disorder_strength,float(np.max(abs(w))),float(mn),float(certified_lower))

if __name__=='__main__':
  rows=[main_grid(n) for n in [64,96,128,160]]
  with open(HERE/'numerical_checks.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['N','D_volume_T0.025','D_Fermi_derivative','j_x_second_order_div_tau','Kubo_like_to_BCD_ratio','Sxx','Syy']);w.writerows(rows)
  zrows=[zeroT(n) for n in [128,256,512,1024,2048]]
  with open(HERE/'zeroT_grid.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['N','uncertified_midpoint_D','occupied_points']);w.writerows(zrows)
  checks=finite_projector_check()
  disorder=disorder_check()
  report='MODEL: m=2,a=1,v=1,Delta=2,b=1,c=1; mu=sqrt(2)+0.002; T=0.025.\n'
  report+='FINITE-T QUADRATURE AND COHERENT RELAXATION:\n'+'\n'.join(map(str,rows))+'\n'
  report+='ZERO-T MIDPOINT CHECKS (NOT RIGOROUS):\n'+'\n'.join(map(str,zrows))+'\n'
  report+='PROJECTOR FINITE DIFFERENCES:\n'+'\n'.join(map(str,checks))+'\n'
  report+='FINITE-BOX SCALAR GAUSSIAN DISORDER GAP:\n'+str(disorder)+'\n'
  (HERE/'numerical_report.txt').write_text(report)
  print(report)
  # figures
  fig,ax=plt.subplots(figsize=(5.6,3.5))
  x=[n for n,*_ in rows]
  ax.plot(x,[v[1] for v in rows],'o-',label=r'$D_{yz}$, volume')
  ax.plot(x,[v[2] for v in rows],'x--',label=r'$D_{yz}$, Fermi derivative')
  ax.plot(x,[v[3] for v in rows],'s-',label=r'$\chi^{\rm coh}_{xyy}/\tau$')
  ax.set_xlabel('Number of $k$ points per direction')
  ax.set_ylabel('Dimensionless response');ax.legend(fontsize=8)
  ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
  fig.tight_layout();fig.savefig(HERE/'fig_quantum_comparison.png',dpi=180);plt.close(fig)
  fig,ax=plt.subplots(figsize=(5.6,3.5))
  n=np.array([16,24,32,48,64,96,128]);lo=np.array([7.05121852223e-7,7.70581912451e-7,7.98840186891e-7,8.3034337308e-7,8.45324958842e-7,8.60828166766e-7,8.68820806085e-7]);hi=np.array([1.08404975708e-6,1.02891648283e-6,9.92525725556e-7,9.60662535312e-7,9.4376402724e-7,9.27584971072e-7,9.19633931235e-7]);
  ax.fill_between(n,lo,hi,alpha=.25,label='Exact rational enclosure')
  ax.plot(n,lo,'o-',label='Certified lower')
  ax.plot(n,hi,'o-',label='Certified upper')
  ax.set_xlabel('Subdivisions $N$ per positive octant axis')
  ax.set_ylabel(r'$D_{yz}$ at $T=0$');ax.legend(fontsize=8)
  ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0));fig.tight_layout()
  fig.savefig(HERE/'fig_interval_certificates.png',dpi=180);plt.close(fig)
  fig,ax=plt.subplots(figsize=(5.6,3.5))
  R1=1.;R2=2.;L0=np.log(2)
  rr=np.linspace(R1,R2,401)
  ff=(np.log(rr/R1)-L0*(rr**2-R1**2)/(R2**2-R1**2))/rr
  ax.plot(rr,ff,label=r'$2\sigma L^2\phi_2/(\chi_{xyy}V^2)\cos\theta^{-1}$')
  ax.axhline(0,linewidth=.6)
  ax.set_xlabel(r'$r/R_1$')
  ax.set_ylabel('Dimensionless radial potential profile')
  fig.tight_layout();fig.savefig(HERE/'fig_corbino_profile.png',dpi=180);plt.close(fig)
