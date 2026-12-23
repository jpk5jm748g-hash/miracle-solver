#!/usr/bin/env python3
"""Analytic discretization bound for all-S sinusoidal control; float roundoff not interval-certified."""
from pathlib import Path
import json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
T=4.; ke=.03; alpha=.2; w=2*np.pi; N=1600; h=T/N
na=101; nf=180
A=np.linspace(0,1,na); F=np.arange(nf)*2*np.pi/nf; t=np.linspace(0,T,N+1)
maxv=-1.; winner=None
for a in A:
    k=np.exp(alpha*a*np.cos(w*t[None,:]+F[:,None]))
    K=np.concatenate((np.zeros((nf,1)),np.cumsum((k[:,1:]+k[:,:-1])*(h/2),axis=1)),axis=1)
    S=np.exp(-ke*t-K)
    Y=1-S[:,-1]-ke*np.trapezoid(S,t,axis=1)
    j=int(np.argmax(Y))
    if Y[j]>maxv: maxv=float(Y[j]); winner=(float(a),float(F[j]))
# composite trapezoid error |K-Kh| <= T*h^2*sup|k''|/12.
kmax=np.exp(alpha); kmin=np.exp(-alpha); m=ke+kmin
Mk=kmax*w*w*(alpha+alpha*alpha)
EK=T*h*h*Mk/12
MS=(ke+kmax)**2+kmax*alpha*w
# both K and Kh >=0, exp(-x) is 1-Lipschitz there.
EQ=(1+ke*T)*EK+ke*T*h*h*MS/12
# bound |Y_aa| by derivatives of K plus exponentially bounded survival
u=alpha*kmax; v=alpha*alpha*kmax
Ma=np.exp(-m*T)*(v*T+u*u*T*T)+ke*(v/m**2+2*u*u/m**3)
# integer number of periods -> K(T) independent of phi
up=(kmax-kmin)/w; vp=2*alpha*kmax/w
Mf=ke*(vp+up*up)/m
# tensor-product linear interpolation bound
EI=Ma/(8*(na-1)**2)+Mf*(2*np.pi/nf)**2/8
res=dict(grid_points=na*nf,time_intervals=N,winner=dict(a=winner[0],phase_rad=winner[1]),trapezoid_grid_max=maxv,
         quadrature_error_bound=float(EQ),interpolation_error_bound=float(EI),
         lower_in_exact_arithmetic=float(maxv-EQ),upper_in_exact_arithmetic=float(maxv+EQ+EI),
         note='Analytic quadrature and interpolation bounds in exact arithmetic, evaluated in float64; floating-point roundoff not independently interval-certified.')
(ROOT/'results'/'acoustic_certificate.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
