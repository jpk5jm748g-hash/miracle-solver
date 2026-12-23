"""Finite spin benchmarks, not fitted cryptochrome. Units: microtesla, microsecond, radian."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import solve,eigh,expm
from scipy.constants import physical_constants,Boltzmann
from scipy.special import roots_hermitenorm
from pathlib import Path
import csv,json,math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; G=.176085963023
pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1.,-1.]).astype(complex)]
def kronall(mats):
    z=np.array([[1]],complex)
    for a in mats: z=np.kron(z,a)
    return z
def vec(x): return x.reshape(-1,order='F')
class RP:
    def __init__(self,hf,ks=1.,kt=1.,rel=0.,J=0.,D=None):
        n=2+len(hf); d=self.d=2**n; self.eye=np.eye(d); self.ks=ks; self.kt=kt
        S=[[kronall([pauli[a]/2 if j==i else np.eye(2) for j in range(n)]) for a in range(3)] for i in range(n)]
        self.Q=self.eye/4-sum(S[0][a]@S[1][a] for a in range(3)); self.T=self.eye-self.Q
        self.v=vec(self.Q/(d//4)); self.row=vec(self.Q.T); self.H0=np.zeros((d,d),complex)
        for j,(i,A) in enumerate(hf):
            for a in range(3):
                for b in range(3): self.H0+=G*A[a,b]*S[i][a]@S[j+2][b]
        self.H0+=J*sum(S[0][a]@S[1][a] for a in range(3))
        if D is not None:
            for a in range(3):
                for b in range(3): self.H0+=D[a,b]*S[0][a]@S[1][b]
        self.Z=[G*(S[0][a]+S[1][a]) for a in range(3)]; K=ks*self.Q+kt*self.T
        self.base=-.5*(np.kron(self.eye,K)+np.kron(K.T,self.eye))+self.comm(self.H0)
        for i in range(2):
            for a in range(3):
                U=2*S[i][a]; self.base+=rel/4*(np.kron(U.conj(),U)-np.eye(d*d))
        self.ZL=[self.comm(z) for z in self.Z]
    def comm(self,H): return -1j*(np.kron(self.eye,H)-np.kron(H.T,self.eye))
    def matrix(self,B): return self.base+sum(float(b)*z for b,z in zip(B,self.ZL))
    def calc(self,B,dB=None):
        L=self.matrix(B); x=solve(-L,self.v,check_finite=False,assume_a="gen"); X=x.reshape((self.d,self.d),order='F'); p=float((self.ks*(self.row@x)).real); pt=float((self.kt*np.trace(self.T@X)).real)
        R=self.v+L@x; err=self.ks*np.sqrt(self.d)*np.linalg.norm(R)/min(self.ks,self.kt)
        out=[p,pt,float(err),float(np.min(np.linalg.eigvalsh((X+X.conj().T)/2))),float(np.linalg.norm(X-X.conj().T))]
        if dB is not None:
            dx=solve(-L,sum(float(b)*z for b,z in zip(dB,self.ZL))@x,check_finite=False,assume_a="gen"); out.append(float((self.ks*self.row@dx).real))
        return out
    def spectral(self,B,k):
        H=self.H0+sum(b*z for b,z in zip(B,self.Z)); e,U=eigh(H); Q=U.conj().T@self.Q@U
        return float(np.sum(abs(Q)**2*k*k/(k*k+(e[:,None]-e[None,:])**2))/(self.d//4))
def field(B,t): return B*np.array([np.sin(t),0,np.cos(t)])
def tangent(B,t): return B*np.array([np.cos(t),0,-np.sin(t)])
def gh(m,B,t,sigma,n):
    x,w=roots_hermitenorm(n); w=w/np.sqrt(2*np.pi); v=field(B,t)
    return float(sum(w[i]*w[j]*w[k]*m.calc(v+sigma*np.array([x[i],x[j],x[k]]))[0] for i in range(n) for j in range(n) for k in range(n)))
def writecsv(name,header,rows):
    with (P/name).open('w') as f:
        wr=csv.writer(f); wr.writerow(header); wr.writerows(rows)
def main():
    exact=RP([(0,np.diag([0.,0.,100.]))],ks=G*50,kt=G*50)
    a=exact.calc(field(50,0))[0]; b=exact.calc(field(50,np.pi/2))[0]
    assert abs(a-.75)<1e-12 and abs(b-19/24)<1e-12
    base=RP([(0,np.diag([0.,0.,100.]))],rel=.05)
    unequal=RP([(0,np.diag([15.,15.,100.]))],ks=1.,kt=.65,rel=.05,J=.2,D=np.diag([.1,.1,-.2]))
    multi=RP([(0,np.diag([15.,15.,100.])),(1,np.diag([-30.,-20.,60.]))],rel=.05,J=.2,D=np.diag([.1,.1,-.2]))
    models={'axial_relax':base,'unequal':unequal,'two_nuclei':multi}; rows=[]; checks=np.zeros(5); minx=1.
    for name,m in models.items():
        for B in [25.,50.,65.]:
            for t in np.linspace(0,np.pi,181):
                p,pt,r,x,h,dp=m.calc(field(B,t),tangent(B,t)); checks[:3]=np.maximum(checks[:3],[r,abs(p+pt-1),h]); minx=min(minx,x)
                fi=dp*dp/(p*(1-p)); rows.append((name,B,np.degrees(t),p,pt,dp,fi,r,x,h))
            for t in np.linspace(0,np.pi,9):
                y=m.calc(field(B,t),tangent(B,t)); eps=1e-5; fd=(m.calc(field(B,t+eps))[0]-m.calc(field(B,t-eps))[0])/(2*eps)
                checks[3:]=np.maximum(checks[3:],[abs(y[0]-m.calc(-field(B,t))[0]),abs(fd-y[-1])])
    writecsv('directional_yields.csv',['model','B_uT','angle_deg','singlet','triplet','dS_dtheta_rad','FI_rad_minus2','residual_bound_est','min_X_eigenvalue_us','X_hermiticity_defect'],rows)
    strengths=[]
    for name,m in models.items():
        for B in np.linspace(0,100,101):
            for t in [0.,np.pi/4,np.pi/2]:
                y=m.calc(field(B,t),field(1,t)); p=y[0]; db=y[-1]; strengths.append((name,B,np.degrees(t),p,db,db*db/(p*(1-p))))
    writecsv('intensity_yields.csv',['model','B_uT','angle_deg','singlet','dS_dB_uT','FI_uT_minus2'],strengths)
    noises=[]
    for sig in [0.,.1,.5,2.]:
        for t in np.linspace(0,np.pi/2,19):
            p3=gh(base,50,t,sig,3); p5=gh(base,50,t,sig,5); noises.append((sig,np.degrees(t),p3,p5,abs(p3-p5)))
    writecsv('gaussian_yields.csv',['sigma_cartesian_uT','angle_deg','GH3','GH5','difference'],noises)
    maxspec=max(abs(exact.calc(field(50,t))[0]-exact.spectral(field(50,t),G*50)) for t in np.linspace(0,np.pi,19))
    m=unequal; L=m.matrix(field(50,.7)); d2=m.d*m.d; aug=np.zeros((d2+2,d2+2),complex); aug[:d2,:d2]=L; aug[d2,:d2]=m.ks*m.row; aug[d2+1,:d2]=m.kt*vec(m.T.T); end=expm(60*aug)@np.r_[m.v,0,0]
    integ=float(abs(end[-2]-m.calc(field(50,.7))[0])); tail=math.exp(-min(m.ks,m.kt)*60)
    iso=RP([(0,80*np.eye(3))],rel=.05); isoerr=max(abs(iso.calc(field(50,t))[0]-iso.calc(field(50,0))[0]) for t in np.linspace(0,np.pi,13))
    results={}
    for name in models:
        for B in [25.,50.,65.]:
            arr=np.array([r[2:] for r in rows if r[0]==name and r[1]==B]); j=np.argmax(arr[:,4]); fi=float(arr[j,4]); results[f'{name}_{int(B)}']={'min':float(arr[:,1].min()),'max':float(arr[:,1].max()),'contrast_grid':float(np.ptp(arr[:,1])),'max_FI_grid':fi,'FI_angle_deg':float(arr[j,0]),'local_CR_N_5deg':float(1/(fi*np.radians(5)**2))}
    nrows=np.array(noises); gp={str(s):float(np.ptp(nrows[nrows[:,0]==s,3])) for s in [0.,.1,.5,2.]}
    T=300.; B=50e-6; Ms=470e3; radius=(3*Boltzmann*T/(4*np.pi*Ms*B))**(1/3); E=physical_constants['Bohr magneton'][0]*2.00231930436256*B; m50=Ms*np.pi/6*(50e-9)**3
    stats={'exact_parallel':a,'exact_perpendicular':b,'exact_contrast':b-a,'gamma_rad_us_uT':G,'Larmor_MHz_50uT':G*50/(2*np.pi),'zeeman_over_kBT_300K':E/(Boltzmann*T),'magnetite_diameter_nm_xi1':2*radius*1e9,'magnetite_xi_50nm':m50*B/(Boltzmann*T),'max_residual_bound_est':checks[0],'max_ledger_error':checks[1],'max_hermiticity_defect':checks[2],'max_reversal_difference':checks[3],'max_derivative_fd_difference':checks[4],'min_integrated_density_eigenvalue':minx,'max_spectral_difference':maxspec,'time_integral_error':integ,'time_tail_bound':tail,'isotropic_rotation_difference':isoerr,'gaussian_GH3_GH5_max_difference':float(nrows[:,4].max()),'gaussian_contrast_grid':gp,'models':results,'direction_rows':len(rows),'intensity_rows':len(strengths),'gaussian_rows':len(noises)}
    print(json.dumps(stats,indent=2),flush=True)
    assert max(checks[:4])<1e-10 and checks[4]<1e-6 and maxspec<1e-10 and minx>-1e-10 and integ<1e-10 and isoerr<1e-10
    (P/'results.json').write_text(json.dumps(stats,indent=2)+'\n')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    for col,y,fn in [(1,'Singlet product probability','direction'),(4,'Fisher information (rad$^{-2}$)','fisher')]:
        fig,ax=plt.subplots(figsize=(6.5,3.6))
        for name in models:
            arr=np.array([r[2:] for r in rows if r[0]==name and r[1]==50]); ax.plot(arr[:,0],arr[:,col],label=name.replace('_',' '))
        ax.set(xlabel='Field angle (degrees)',ylabel=y,xlim=(0,180)); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(P/(fn+'.pdf')); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,3.6))
    for t in [0.,45.,90.]:
        arr=np.array([r[1:] for r in strengths if r[0]=='axial_relax' and r[2]==t]); ax.plot(arr[:,0],arr[:,2],label=f'{t:g} degrees')
    ax.axvspan(25,65,color='grey',alpha=.15,label='geomagnetic range'); ax.set(xlabel='Field intensity (microtesla)',ylabel='Singlet product probability'); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(P/'intensity.pdf'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,3.6))
    for sig in [0.,.5,2.]:
        arr=nrows[nrows[:,0]==sig]; ax.plot(arr[:,1],arr[:,3],label=f'sigma = {sig:g} microtesla')
    ax.set(xlabel='Field angle (degrees)',ylabel='Mean singlet probability'); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(P/'gaussian.pdf'); plt.close(fig)
    print(json.dumps(stats,indent=2))
if __name__=='__main__': main()
