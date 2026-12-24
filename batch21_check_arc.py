import numpy as np
from scipy.integrate import quad
beta=10.0; mu=0.0; c=0.0; r=0.5   # encloses z0=i*pi/beta=0.314i only (3pi/beta=0.94>r)
eps0=-0.2; Gam=0.05
G=lambda z: 1/(z-eps0+1j*Gam)
f=lambda z: 1/(np.exp(beta*(z-mu))+1)
lhs=quad(lambda E: -np.imag(f(E)*G(E))/np.pi, c-r, c+r, limit=400, points=[eps0])[0]
def arc(th):
    z=c+r*np.exp(1j*(np.pi-th)); dz=-1j*r*np.exp(1j*(np.pi-th))
    return f(z)*G(z)*dz
I=quad(lambda t: np.real(arc(t)),0,np.pi,limit=400)[0]+1j*quad(lambda t: np.imag(arc(t)),0,np.pi,limit=400)[0]
naive=-np.imag(I)/np.pi
z0=mu+1j*np.pi/beta
print(lhs, naive, naive+2/beta*np.real(G(z0)))
