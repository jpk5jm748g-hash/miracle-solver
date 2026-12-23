"""Directed interval certificate for the classical flux and conservative quantum enclosure.
All material parameters are specified decimal model values, not measured constants.
Requires correct mpmath.iv outward arithmetic. Bounds cover the full BZ and alias sum.
"""
from mpmath import iv
import json
from pathlib import Path
iv.dps=22
I=iv.mpf
pi=iv.pi
# Use decimal values explicitly specified in paper; h and kB and e exact SI.
a=I('5e-10'); b=I('2e-10'); s=I('.25'); beta=b/a
m=40*I('1.66053906892e-27'); eps=I('8.8541878188e-12'); e=I('1.602176634e-19'); kB=I('1.380649e-23'); w0=I('1e14'); h=I('6.62607015e-34'); gamma=I('.02')
C=e**2/(eps*m*a**3*beta**2*w0**2); scale=kB*100*w0/a**2
N=16; J=3
# Aliases omitted outside [-J,J]^2. First shell and a geometric ratio bound.
first=8*(J+1)*iv.exp(-s*s*pi*pi*(2*J+1)**2); ratio=2*iv.exp(-8*s*s*pi*pi*(J+1)); tail=C*beta*first/(1-ratio)

def hull(l,u): return I([l.a,u.b])
def f0(r):
    if r==0: return beta
    return (1-iv.exp(-beta*r))/r

def cert(dnm):
    D=I(dnm)*I('1e-9')/a
    lo=I(0); hi=I(0); glo=I(0); gmax=I(0); Amax=I(1)
    for i in range(N):
        x=hull(pi*i/N,pi*(i+1)/N)
        for j in range(N):
            y=hull(pi*j/N,pi*(j+1)/N)
            A=I(1); g=I(0)
            for p in range(-J,J+1):
                for q in range(-J,J+1):
                    r=iv.sqrt((x+2*pi*p)**2+(y+2*pi*q)**2)
                    f=hull(f0(r.b),f0(r.a))*iv.exp(-s*s*r*r)
                    A+=C*f
                    g+=C*f*(1-iv.exp(-beta*r))*iv.exp(-(D-beta)*r)/2
            A+=hull(I(0),tail); g+=hull(I(0),tail/2)
            # g may have an infinitesimally negative lower endpoint from rounding at zero.
            L=max(g.a,I(0)); U=g.b
            lo+=gamma*L**2/(2*(L**2+gamma**2*A.b))
            hi+=gamma*U**2/(2*(U**2+gamma**2*A.a))
            if U>gmax: gmax=U
            if A.b>Amax: Amax=A.b
    cllo=(scale*lo/N**2).a; clhi=(scale*hi/N**2).b
    # x >= R, x^2 - A - |g| >= (1 - (Amax+gmax)/R^2)*x^2.
    # Integrate the resulting x^-6 bound. Weight monotonicity gives a lower bound on Qq.
    best=I(0); best_R=None
    for ri in range(115,251):
        R=I(ri)/100; z=1-(Amax+gmax)/R**2
        if z.a<=0: continue
        freq=scale/(2*pi)*4*gamma**2*gmax**2/(5*R**5*z**4)
        X=h*w0*R/(2*pi*kB*300); thermal=X**2*iv.exp(-X)/(1-iv.exp(-X))**2
        v=(thermal*max(I(0),cllo-freq.b)).a
        if v>best: best=v; best_R=ri/100
    # Integer outward reporting; use iv floor via conservative conversion with 1 W margin.
    import math
    low=lambda z:math.floor(float(z.a))-1
    high=lambda z:math.ceil(float(z.b))+1
    return {'d_nm':dnm,'classical_W_m2':[low(cllo),high(clhi)],'quantum_W_m2':[max(0,low(best)),high(clhi)],'lower_bound_R':best_R,'A_upper':str(Amax),'g_upper':str(gmax),'alias_tail_upper':str(tail.b)}
if __name__=='__main__':
    rows=[]
    for d in ['0.2','0.5','1.0','2.0','5.0']:
        r=cert(d); rows.append(r); print(r,flush=True)
    (Path(__file__).parent/'lattice_certificate.json').write_text(json.dumps({'assumptions':'mpmath.iv outward arithmetic; exact decimal model constants; 16x16 equal cells in quadrant, analytic reciprocal and frequency tails; integer endpoints padded by 1 W/m2 (float conversion error negligible at these magnitudes, <1e-5 W/m2).','results':rows},indent=2)+'\n')
