"""Independent high-precision re-evaluation via direct Fourier convolution.
This is a cross-check only; the formal certificate is rational.
"""
import mpmath as mp
mp.mp.dps=70
J=35
q={n:mp.e**(-mp.mpf(n*n)/2) for n in range(-J,J+1)}
f={n:(q[n] if n else mp.mpf(0)) for n in range(-J,J+1)}
S2=mp.fsum([f[n]**2 for n in range(-J,J+1)])
F4=mp.fsum([mp.fsum([f.get(k,0)*f.get(s-k,0) for k in range(-J,J+1)])**2 for s in range(-2*J,2*J+1)])
D4=mp.fsum([n**4*mp.e**(-n*n) for n in range(1,J+1)])
T=mp.fsum([(j*j+j*k+k*k)*mp.e**(-j*j-j*k-k*k) for j in range(1,J+1) for k in range(1,J+1)])
for gamma in [1,2,4]:
    x=6*gamma**2*D4+24*gamma**3*T+gamma**4*(3*F4+18*S2**2)
    print('gamma',gamma,'fourth=',mp.nstr(x,55))
