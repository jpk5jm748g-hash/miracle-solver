#!/usr/bin/env python3
"""Independent deterministic tests of V175's finite-clock spectral formulas.
Tests do not constitute a proof of mixing or zero Drude for the quartic model.
"""
import json, math
import numpy as np
from scipy.integrate import quad

cases=0
maximum_relative_error=0.0


def ck(cond, desc):
    global cases
    cases+=1
    if not cond: raise AssertionError(desc)


def spectrum(freq,weight):
    f=np.asarray(freq,dtype=float)
    w=np.asarray(weight,dtype=float)
    assert all(w>=0)
    return f,w


def kernel_B(eta,clock,omega):
    a=eta-1j*omega
    b=2*eta-1j*omega
    return -np.expm1(-a*clock)/a + 2*np.expm1(-b*clock)/b


def q_finite(f,w,r,R,S):
    def fun(logeta):
        eta=math.exp(logeta)
        vals=kernel_B(eta,S,f)
        return 3*eta**2*float(np.sum(w*np.abs(vals)**2))
    return quad(fun,math.log(r),math.log(R),epsabs=1e-11,epsrel=1e-10,limit=450)[0]


def w_filter(f,w,eta):
    return float(np.sum(w*(3*eta*f*f)/((eta*eta+f*f)*(4*eta*eta+f*f))))


def band_exact(f,w,r,R):
    active=(f!=0)
    fa=f[active];wa=w[active]
    return float(np.sum(wa*0.5*np.log((4*R**2+fa**2)*(r**2+fa**2)/((R**2+fa**2)*(4*r**2+fa**2)))))

f,w=spectrum([0,0.2,-0.2,1.25,-1.25,3.7,-3.7],[0.23,0.1,0.1,0.18,0.18,0.105,0.105])
m=float(sum(w));D=float(sum(w[f==0]));m2=float(sum(w*f*f))
ck(abs(m-1)<1e-13,'mass')
for n in (2,3,4,6,8,12,20,32):
    r,R,S=1/n,n,n*n
    Q=q_finite(f,w,r,R,S)
    I=band_exact(f,w,r,R)
    tail=3*m/(r*S)*(math.exp(-r*S)+.5*math.exp(-2*r*S))
    ck(abs(Q-I)<=tail+1e-10,f'clock error at n={n}: {abs(Q-I)}>{tail}')
    ck(0<=I<=math.log(2)*(m-D)+1e-10,'partial monotone mass')
    ck(Q>=-1e-10,'Q nonnegative')
    IR=band_exact(f,w,1e-18,r)
    uv=band_exact(f,w,R,1e18)
    ck(uv<=3*m2/(8*R*R)+1e-9,'UV tail upper')
    ck(abs(Q-math.log(2)*(m-D)) <= IR+uv+tail+1e-9,'full residual')

for freq in (0.0,0.2,1.25,3.7,10.0):
    for eta in (0.03,0.2,0.8,2.0,10.0):
        ff=np.asarray([freq])
        WW=w_filter(ff,np.asarray([1.0]),eta)
        wave=kernel_B(eta,1e5,ff)
        ck(abs(WW-3*eta*float(abs(wave[0])**2))<1e-9,'factorization')

# Eigenmode check for the exactly decoupled canonical CM oscillator:
nu=0.83
for Q,P in ((1.2,0.1),(-0.4,1.5),(0.9,-1.2)):
    for omega in (nu,-nu):
        # L(P+i omega Q)=-nu^2 Q+i omega P=i omega (P+i omega Q)
        left=-nu**2*Q + 1j*omega*P
        right=1j*omega*(P+1j*omega*Q)
        ck(abs(left-right)<1e-12,'CM eigenmode')

# Exact original quartic Hamiltonian check on BOTH graph topologies.
# The CM pair is decoupled because every bond force sums to zero.
rng=np.random.default_rng(175)
for topology in ('T','M'):
    for N in (3,4,5):
        V=N**3
        for _ in range(10):
            q=rng.normal(size=(N,N,N));p=rng.normal(size=(N,N,N))
            grad=(nu**2)*q.copy()
            for i in range(N):
                for j in range(N):
                    for k in range(N):
                        src=(i,j,k)
                        dsts=[((i+1)%N, (-j)%N if (topology=='M' and i==N-1) else j,k),
                              (i,(j+1)%N,k), (i,j,(k+1)%N)]
                        for dst in dsts:
                            delta=q[dst]-q[src]
                            bond_force=1.7*delta+0.23*delta**3
                            grad[dst]+=bond_force
                            grad[src]-=bond_force
            Q=np.sum(q)/math.sqrt(V);P=np.sum(p)/math.sqrt(V)
            LQ=P;LP=-np.sum(grad)/math.sqrt(V)
            ck(abs(LP+nu*nu*Q)<3e-12,'quartic CM force sum '+topology)
            for omega in (nu,-nu):
                ck(abs(LP+1j*omega*LQ-1j*omega*(P+1j*omega*Q))<3e-12,
                   'quartic Koopman affine eigenmode '+topology)

# The correct limiting wavelet mass is log(2)*(m-D), not log(2)*m.
Q32=q_finite(f,w,1/32,32,32**2)
ck(Q32 < math.log(2)*m-0.05, 'positive zero atom survives the reconstruction')
result={'version':'V175','independent_numerical_cases':cases,'pass':True,
        'test_spectrum_total_mass':m,'test_spectrum_drude_atom':D,
        'sum_rule_target':math.log(2)*(m-D),'finite_clock_Q_n32':Q32,
        'statement':'Deterministic toy spectra check only; not a zero-Drude proof for original quartic Hamiltonian.'}
with open('V175_VERIFICATION.json','w') as fp:json.dump(result,fp,indent=2)
print(json.dumps(result,indent=2))
