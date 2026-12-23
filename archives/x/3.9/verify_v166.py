"""Independent finite-grid group-law checks for the V166 analytical theorem.
These finite calculations do not certify N->infinity, eta->0, or Fourier hydrodynamics.
"""
import numpy as np
from scipy.integrate import solve_ivp
import json
from pathlib import Path

ROOT=Path('/mnt/data/thermal_v166_work')
rng=np.random.default_rng(16620261101)
nu,Om,g=.8,1.1,.41
records=[]

def V(r): return .5*Om**2*r**2+.25*g*r**4
def dV(r): return Om**2*r+g*r**3

def site_energy(q,p):
    h=.5*(p*p+nu**2*q*q)
    for a in range(3):
        h+=.5*(V(np.roll(q,-1,axis=a)-q)+V(q-np.roll(q,1,axis=a)))
    return h

def energy(q,p):
    E=np.sum(.5*(p*p+nu**2*q*q))
    for a in range(3): E+=np.sum(V(np.roll(q,-1,axis=a)-q))
    return E

def winding(q,p):
    return -0.5*np.sum((p+np.roll(p,-1,axis=0))*dV(np.roll(q,-1,axis=0)-q))

def field(x):
    for axis in range(3):x=np.flip(x,axis=axis)
    # x -> -x mod N (np.flip maps x -> -x-1; roll by 1 fixes it)
    for axis in range(3):x=np.roll(x,1,axis=axis)
    return x

def flow(q,p,t):
    shape=q.shape;n=q.size
    def rhs(time,y):
        q=y[:n].reshape(shape);p=y[n:].reshape(shape)
        force=-nu**2*q
        for axis in range(3):
            force+=dV(np.roll(q,-1,axis=axis)-q)-dV(q-np.roll(q,1,axis=axis))
        return np.ravel(np.concatenate((p.ravel(),force.ravel())))
    sol=solve_ivp(rhs,(0,t),np.r_[q.ravel(),p.ravel()],rtol=3e-11,atol=2e-12)
    assert sol.success
    return sol.y[:n,-1].reshape(shape), sol.y[n:,-1].reshape(shape)

def shift(x,a): return np.roll(x,a,axis=(0,1,2))

def selection(q,p,psi):
    h=site_energy(q,p);Ji=winding(q,p)/np.sqrt(h.size)
    hi=site_energy(field(q),field(p));Jii=winding(field(q),field(p))/np.sqrt(h.size)
    group = []
    for a in np.ndindex(h.shape):
        B=float(np.sum(psi*shift(h,a)))
        Bi=float(np.sum(psi*shift(hi,a)))
        group.append((Ji,B,Jii,Bi))
    projections=[]
    for n in range(4):
        positive=sum(j*b**n for j,b,ji,bi in group)
        inverted=sum(ji*bi**n for j,b,ji,bi in group)
        normalized=(positive+inverted)/(2*len(group))
        scale=max(abs(positive),abs(inverted),1.0)/(2*len(group))
        projections.append((float(normalized),float(scale)))
    return projections, float(Ji), float(Jii), float(np.max(np.abs(hi-field(h))))

for N in (3,4):
    q=rng.normal(0,0.45,(N,N,N));p=rng.normal(0,0.55,(N,N,N))
    psi=rng.normal(size=(N,N,N));psi-=np.mean(psi)
    H0=energy(q,p)
    # A nonzero time tests that the original flow commutes with symmetries.
    q1,p1=flow(q,p,.17); q1_inv,p1_inv=flow(field(q),field(p),.17)
    comm_err=max(float(np.max(np.abs(q1_inv-field(q1)))),float(np.max(np.abs(p1_inv-field(p1)))))
    H_err=abs((energy(q1,p1)-H0)/H0)
    projection, J,Ji, h_err=selection(q1,p1,psi)
    for degree in (0,1,2):
        value,scale=projection[degree]
        assert abs(value)<2e-10*scale, (N,degree,value,scale)
    assert abs(J+Ji)<1e-10
    assert h_err<1e-10
    assert comm_err<2e-9 and H_err<1e-9
    records.append({'N':N,'g':g,'time':.17,'energy_relative_error':H_err,'inversion_flow_error':comm_err,
        'local_energy_inversion_error':h_err,'winding_inversion_error':abs(J+Ji),
        'zero_to_second_orbit_projections':[v for v,_ in projection[:3]],
        'third_orbit_projection':projection[3][0],
        'third_not_symmetry_forced':bool(abs(projection[3][0])>1e-9)})

# Check exact Taylor remainder bound independently on real amplitudes.
for _ in range(2000):
    B=float(rng.uniform(-4,4));eps=float(rng.uniform(-.35,.35))
    error=abs(np.exp(-eps*B)-(1-eps*B+eps**2*B**2/2))
    upper=abs(eps)**3*abs(B)**3*np.exp(abs(eps)*abs(B))/6
    assert error <= upper*(1+3e-13)+1e-13
result={'status':'PASS','scope':'finite actual 3D quartic Hamiltonian group check and analytic Taylor bound',
'checks':'N=3,N=4 true 27/64-site flows; exact inversion and periodic translation group; 2,000 scalar remainders',
'records':records,'explicit_not_verified':['bulk DC infrared law','Drude zero','nonstationary N^2 Fourier replacement']}
(ROOT/'V166_VERIFICATION.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
