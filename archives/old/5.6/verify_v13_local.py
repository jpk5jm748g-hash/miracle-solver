"""V13 exact chart-cancellation check and unprojected-equation spectral diagnostics.
The numerical discretization is only a diagnostic of the analytical full-field weak limit."""
import json, math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import sympy as s
from scipy.linalg import expm
root=Path(__file__).resolve().parent
r=F(1,500); beta=(1+r)/(1-5*r)
A=F(28,5)+F(7,5)*r+beta*(F(357,50)+F(287,50)*r)
B=F(7,2)+F(7,5)*r+beta*(F(7,5)+F(7,5)*r)
assert 0<B<A<13 and F(7,50)/(10*13)<r
assert F(2,5)**2+F(251,200)**2<F(7,5)**2
assert 1+F(39,10)**2<F(41,10)**2
x,y,w,v=s.symbols('x y w v',real=True);u=x+s.I*y;d2=x*x+y*y+v*v;d=2*x+d2
nf=-s.I*s.Rational(7,5)*d2+(-s.I*s.Rational(7,5)*d+(s.Rational(1,2)-s.I*s.Rational(9,20))*w)*u
nr=-s.Rational(7,5)*(d2+d*w)
assert s.expand(s.im(nf)-s.Rational(39,10)*s.re(nf)-nr-(-s.Rational(7,5)*d*(x+s.Rational(39,10)*y)+(s.Rational(2,5)*x-s.Rational(251,200)*y)*w+s.Rational(7,5)*d2*w))==0
radius=F(7,50)/(100*13)
# Full normalized field x+iy and reservoir w on the slow ring. ETD2 in the moving frame.
# E, phi_1 and phi_2 calculated by augmented matrix exponential, valid at the neutral mode.
def run(eps,N,steps):
    T=.5; h=T/steps; q=15*np.pi/16; X=np.arange(N)*16/N; kslow=2*np.pi*np.fft.fftfreq(N,d=16/N);k=eps*kslow;delta=eps**3
    E=[];F1=[];F2=[]
    for kk in k:
        A=np.array([[-.1*kk*kk-1j*q*kk,.5*kk*kk,.5],[-.5*kk*kk-2.8,-.1*kk*kk-1j*q*kk,-.45],[-2.8,0,-2.4]],complex)
        A=(A+1j*q*kk*np.eye(3))/eps**2
        Z=np.zeros((9,9),complex);Z[:3,:3]=h*A;Z[:3,3:6]=np.eye(3);Z[3:6,6:]=np.eye(3);p=expm(Z)
        E.append(p[:3,:3]);F1.append(h*p[:3,3:6]);F2.append(h*p[:3,6:])
    E,F1,F2=map(np.array,(E,F1,F2))
    theta=.15*np.cos(2*np.pi*X/16)+.10*np.sin(4*np.pi*X/16)
    state=np.fft.fft(np.array([np.zeros(N),theta,np.zeros(N)]).T,axis=0)
    def mul(a,b):return np.einsum('nij,nj->ni',a,b)
    def nonlinear(A):
        x,y,w=(delta*np.fft.ifft(A,axis=0).real).T;u=x+1j*y;d2=x*x+y*y;d=2*x+d2
        nf=-1j*1.4*d2+(-1j*1.4*d+(.5-.45j)*w)*u;nr=-1.4*(d2+d*w)
        return np.fft.fft(np.array([nf.real,nf.imag,nr]).T,axis=0)/(delta*eps**2)
    for _ in range(steps):
        a=nonlinear(state);pred=mul(E,state)+mul(F1,a);b=nonlinear(pred);state=pred+mul(F2,b-a)
    u=np.fft.ifft(state,axis=0).real;phase=np.angle(1+delta*(u[:,0]+1j*u[:,1]))/delta
    target=.15*np.cos(2*np.pi*X/16)*np.exp(-2.05*(2*np.pi/16)**2*T)+.10*np.sin(4*np.pi*X/16)*np.exp(-2.05*(4*np.pi/16)**2*T)
    return float(np.sqrt(np.mean((phase-target)**2))),float(np.min(np.abs(1+delta*(u[:,0]+1j*u[:,1]))))
rows=[]
for d in (3,5,9,17):
    a,m=run(1/d,32,250);b,n=run(1/d,64,500);rows.append({'epsilon':1/d,'rms_N32_dt002':a,'rms_N64_dt001':b,'absolute_error_difference':abs(a-b),'min_final_normalized_modulus':n})
res={'K':13,'chart_bound_radius':str(r),'A':str(A),'B':str(B),'initial_radius':str(radius),'improvement':str(F(25,13)),'phase_diagnostics':rows}
(root/'results/v13_local_checks.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
