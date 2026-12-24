# Closed form of the CSL rate of a uniform sphere (book eq. 12.6.22) via the
# overlap-volume representation; compares with direct quadrature of (12.6.22).
# Units: rate divided by lambda*(M/m0)^2.  r = r_C.
import math
from math import comb, erf, exp, sqrt, pi
from scipy.integrate import quad

def moments(c, L, r, kmax):
    a, b = -c, L - c
    M = [r*sqrt(pi)*(erf(b/(2*r)) - erf(a/(2*r))),
         2*r*r*(exp(-a*a/(4*r*r)) - exp(-b*b/(4*r*r)))]
    for k in range(2, kmax+1):
        M.append(2*r*r*(a**(k-1)*exp(-a*a/(4*r*r)) - b**(k-1)*exp(-b*b/(4*r*r)))
                 + 2*r*r*(k-1)*M[k-2])
    return M

def J(n, c, L, r):
    # int_0^L s^n exp(-(s-c)^2/(4 r^2)) ds
    M = moments(c, L, r, n)
    return sum(comb(n, j)*c**(n-j)*M[j] for j in range(n+1))

def poly_ov(R):
    # V_ov(s) = (pi/12)(4R+s)(2R-s)^2 = (pi/12)(16R^3 - 12R^2 s + s^3)
    return {0: pi/12*16*R**3, 1: -pi/12*12*R**2, 3: pi/12}

def rate_closed(R, d, r):
    V = 4*pi*R**3/3
    L = 2*R
    P = poly_ov(R)
    t1 = sum(cf*4*pi*J(n+2, 0.0, L, r) for n, cf in P.items())
    t2 = sum(cf*J(n+1, d, L, r) for n, cf in P.items())
    t3 = sum(cf*J(n+1, -d, L, r) for n, cf in P.items())
    return (t1 - 4*pi*r*r/d*(t2 - t3))/V**2

def B(z):
    if abs(z) < 1e-3:
        return 1 - z*z/10
    return 3*(math.sin(z) - z*math.cos(z))/z**3

def sinc(z):
    return 1.0 if z == 0 else math.sin(z)/z

def rate_quad(R, d, r):
    f = lambda y: y*y*exp(-y*y)*B(y*R/r)**2*(1 - sinc(y*d/r))
    v, _ = quad(f, 0, 12, limit=400, epsabs=1e-14, epsrel=1e-12)
    return 4/sqrt(pi)*v

if __name__ == "__main__":
    for (R, d) in [(0.3, 0.5), (1.0, 1.0), (2.04, 1.0), (0.5, 3.0), (2.0, 0.2)]:
        a, b = rate_closed(R, d, 1.0), rate_quad(R, d, 1.0)
        print(R, d, a, b, abs(a-b))
