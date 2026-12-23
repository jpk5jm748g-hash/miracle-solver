import numpy as np
from scipy.constants import e,hbar,m_e,k,epsilon_0
from scipy.linalg import solve_banded
from scipy.integrate import trapezoid
from scipy.interpolate import CubicSpline
from pathlib import Path
from transport import M,MB,U,EF,TEMP,A,K,current
BASE=Path(__file__).resolve().parents[1]

def solve(V,dx=.1,de=.00025,b=1.5,w=5.,temp=TEMP,initial=None, tol=2e-8):
    n=round((2*b+w)/dx); dx=(2*b+w)/n; x=(np.arange(n)+.5)*dx
    mask=(x<b)|(x>=b+w); mass=np.where(mask,MB,M)
    mm=np.r_[M,mass,M]; t=K/dx**2*2/(mm[:-1]+mm[1:]); t0=K/M/dx**2
    E=np.arange(-V+de/2,.65,de); kt=k*temp/e
    fl=kt*np.logaddexp(0,(EF-E)/kt); fr=kt*np.logaddexp(0,(EF-V-E)/kt)
    def se(z):
        q=z/(2*t0)-1
        return t0*np.where(abs(q)<=1,q-1j*np.sqrt(np.maximum(0,1-q*q)),q-np.sign(q)*np.sqrt(np.maximum(0,q*q-1)))
    sL=t[0]**2/(E-t0-t[0]-se(E)); sR=t[-1]**2/(E+V-t0-t[-1]-se(E+V)); gl=-2*sL.imag; gr=-2*sR.imag
    lin=V*x/(2*b+w); phi=lin.copy() if initial is None else initial+lin
    # constant permittivity 12.5 eps0; cell-centered Dirichlet at physical faces; undoped active region.
    band=np.zeros((3,n)); band[0,1:]=1; band[2,:-1]=1; band[1]=-2; band[1,[0,-1]]=-3
    pref_n=M*m_e/(np.pi*hbar**2)*e/(dx*1e-9)/(2*np.pi)
    pref_i=e*M*m_e/(2*np.pi**2*hbar**3)*e**2*A
    for it in range(150):
        diag=E[None,:]-(U*mask-phi+t[:-1]+t[1:])[:,None]+0j
        diag[0]-=sL; diag[-1]-=sR
        # exact Thomas factorization, two endpoint columns
        d=diag.copy()
        for j in range(1,n): d[j]-=t[j]**2/d[j-1]
        a=np.empty_like(d); a[0]=1
        for j in range(1,n): a[j]=-t[j]*a[j-1]/d[j-1]
        a[-1]/=d[-1]
        for j in range(n-2,-1,-1): a[j]=(a[j]-t[j+1]*a[j+1])/d[j]
        c=np.empty_like(d); c[-1]=1/d[-1]
        for j in range(n-2,-1,-1): c[j]=-t[j+1]*c[j+1]/d[j]
        den=pref_n*trapezoid(abs(a)**2*(gl*fl)[None,:]+abs(c)**2*(gr*fr)[None,:],E,axis=1)
        correction=solve_banded((1,1),band,e*den/(12.5*epsilon_0)*(dx*1e-9)**2)
        err=np.max(abs(lin+correction-phi))
        if err<tol: break
        phi+=.4*(lin+correction-phi)
    else: raise RuntimeError(('Poisson failed',V,err))
    T=gl*gr*abs(a[-1])**2; I=pref_i*trapezoid(T*(fl-fr),E)
    assert np.max(T)<=1+1e-9
    assert np.max(abs(a[-1]-c[0]))<1e-8*max(1,np.max(abs(a[-1])))
    return I,phi-lin,err,it+1,x,phi,den,T,E

if __name__=='__main__':
    V=np.linspace(0,.65,131); rows=[]; prev=None
    for v in V:
        I,prev,err,it,*_=solve(v,initial=prev)
        rows.append([v,I,err,it])
    np.savetxt(BASE/'data/iv_sp.csv',rows,delimiter=',',header='voltage_V,current_A,poisson_fixedpoint_residual_V,iterations',comments='')
    r=np.array(rows); cs=CubicSpline(r[:,0],r[:,1]); jj=np.argmin(cs(V,1)); bias=V[jj]; print('SP peak',V[np.argmax(r[:,1])],max(r[:,1]),'NDC',bias,cs(bias),cs(bias,1),'residual',max(r[:,2]))
    checks=[]
    for v in [0,.1,.15,.2,bias,.25,.3,.4,.5,.65]:
        a=solve(v,.1,.00025); b=solve(v,.05,.000125); checks.append([v,a[0],b[0],a[2],b[2]])
    np.savetxt(BASE/'data/sp_refinement.csv',checks,delimiter=',',header='voltage_V,I_coarse_A,I_fine_A,res_coarse_V,res_fine_V',comments='')
    I,_,err,it,x,phi,den,T,E=solve(bias,.05,.000125)
    np.savetxt(BASE/'data/sp_profile.csv',np.column_stack([x,phi,den]),delimiter=',',header='z_nm,phi_V,n_m-3',comments='')
    print('SP refinement max abs',np.max(abs(np.array(checks)[:,1]-np.array(checks)[:,2])))
