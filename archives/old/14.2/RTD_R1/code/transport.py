import numpy as np
from scipy.constants import e,hbar,m_e,k
from scipy.integrate import trapezoid
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]
M=0.043; MB=0.15; U=0.75; EF=0.095; TEMP=300.; A=0.49e-12
K=hbar*hbar/(2*m_e*e)*1e18

def transmission(E,V,dx=.1,b=1.5,w=5.):
    n=round((2*b+w)/dx); dx=(2*b+w)/n
    x=(np.arange(n)+.5)*dx; mask=(x<b)|(x>=b+w)
    mass=np.where(mask,MB,M); u=U*mask-V*x/(2*b+w)
    mm=np.r_[M,mass,M]; t=K/dx**2*2/(mm[:-1]+mm[1:]); t0=K/M/dx**2
    def selfenergy(z):
        q=z/(2*t0)-1
        return t0*np.where(abs(q)<=1,q-1j*np.sqrt(np.maximum(0,1-q*q)),q-np.sign(q)*np.sqrt(np.maximum(0,q*q-1)))
    sl0=selfenergy(E); sr0=selfenergy(E+V)
    sL=t[0]**2/(E-t0-t[0]-sl0); sR=t[-1]**2/(E+V-t0-t[-1]-sr0)
    d=E-u[0]-t[0]-t[1]-sL+0j; g=1/d
    for j in range(1,n):
        d=E-u[j]-t[j]-t[j+1]-t[j]**2/d
        if j==n-1: d=d-sR
        g=g*t[j]/d
    return 4*(-sL.imag)*(-sR.imag)*abs(g)**2

def current(V,dx=.1,de=.0002,b=1.5,w=5.,temp=TEMP):
    E=np.arange(de/2,.65,de); kt=k*temp/e
    T=transmission(E,V,dx,b,w)
    supply=kt*np.logaddexp(0,(EF-E)/kt)-kt*np.logaddexp(0,(EF-V-E)/kt)
    pref=e*M*m_e/(2*np.pi**2*hbar**3)*e**2
    return pref*trapezoid(T*supply,E)*A

def sweep(dx=.1,de=.0002,b=1.5,w=5.,temp=TEMP):
    V=np.linspace(0,.9,226)
    return V,np.array([current(v,dx,de,b,w,temp) for v in V])
if __name__=='__main__':
    from scipy.signal import find_peaks
    from scipy.interpolate import CubicSpline
    V,I=sweep(.2,.0004); _,I2=sweep(.1,.0002); _,I3=sweep(.05,.0001)
    np.savetxt(BASE/'data/iv.csv',np.column_stack([V,I,I2,I3]),delimiter=',',header='voltage_V,I_dx0.2_A,I_dx0.1_A,I_dx0.05_A',comments='')
    cs=CubicSpline(V,I3); G=cs(V,1); peaks=find_peaks(I3)[0]; valleys=find_peaks(-I3)[0]; j=np.argmin(G)
    print('peak',[(V[p],I3[p]) for p in peaks],'valley',[(V[p],I3[p]) for p in valleys], 'gmin',V[j],I3[j],G[j], 'diff',np.max(abs(I3-I2)),np.max(abs(I2-I)))
    E=np.linspace(.00005,.65,4001); test=np.array([transmission(E,v,.05) for v in np.arange(10)/10])
    print('T max',test.max(),'min',test.min())
    assert test.min()>=0 and test.max()<=1+1e-9
    assert abs(I3[0])<1e-16
    np.savetxt(BASE/'data/transmission.csv',np.column_stack([E,test.T]),delimiter=',',header='energy_eV,'+','.join('V'+str(i/10) for i in range(10)),comments='')
