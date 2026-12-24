#!/usr/bin/env python3
"""Numerical polynomial witness for the R1 (240.6 GHz) or R2 (113.0 GHz) reduced-circuit orbit on the
stitched R1 spline.  NOT the proof: the proof is rtd_validate.py (outward-rounded interval a posteriori
check, adapted from RTD_R12/code/r4_validate_orbit.py).  Usage: rtd_witness.py R1|R2"""
import numpy as np, json, os, sys
from fractions import Fraction
from math import comb
from scipy.interpolate import PPoly
from scipy.integrate import solve_ivp
from scipy.optimize import root
from numpy.polynomial import polynomial as poly
HERE=os.path.dirname(os.path.abspath(__file__)); DD=os.path.join(HERE,'rtd_data')
tag=sys.argv[1]
S=json.load(open(os.path.join(DD,'r31_R1_stitched.json')))
knots=np.array([float(Fraction(x)) for x in S['knots_V']]); co=np.array([[float(Fraction(x)*1000) for x in z] for z in S['stitched_coefficients_A']])
F=PPoly(co[:,::-1].T,knots); dF=F.derivative()
if tag=='R1':
    par=json.load(open(os.path.join(DD,'oscillator.json'))); orb=json.load(open(os.path.join(DD,'r2_orbit.json')))[-1]
else:
    par=json.load(open(os.path.join(DD,'r2_refine.json')))['best']['efficiency']; orb=json.load(open(os.path.join(DD,'r2_best_orbit.json')))[-1]
C=par['C_fF']; Cp=par['Cp_fF']; L=par['L_pH']; R=par['Rs_ohm']; Gr=par['Gr_mS']; G=Gr+par['Gl_mS']; Vs=par['bias_supply_V']
y0=np.array(orb['initial'],dtype=float); T=orb['period_ps']; assert y0[0]==Vs
A=np.array([[-(1000/R+G)/Cp,1000/R/Cp,1/Cp],[1000/R/C,-1000/R/C,0],[-1000/L,0,0]]); b=np.array([G*Vs/Cp,0,1000*Vs/L])
def fun(t,p): return A@p+b-np.array([0,F(p[1])/C,0])
def res(x):
    y=np.r_[Vs,x[:2]]; s=solve_ivp(fun,(0,x[2]),y,method='DOP853',rtol=1e-13,atol=1e-15); return s.y[:,-1]-y
sol=root(res,np.r_[y0[1:],T],tol=1e-13); x=sol.x; print('shoot residual',np.max(np.abs(res(x))),'correction',x-np.r_[y0[1:],T],flush=True)
y0=np.r_[Vs,x[:2]]; T=float(x[2])
def f(t,y):
    p=y[:3]; J=A.copy(); J[1,1]-=dF(p[1])/C
    return np.r_[fun(t,p),(J@y[3:].reshape(3,3)).ravel()]
s=solve_ivp(f,(0,T),np.r_[y0,np.eye(3).ravel()],method='DOP853',rtol=2.3e-14,atol=2e-16,dense_output=True,max_step=.003)
assert s.success
ts=[];ps=[]
for it in s.sol.interpolants:
    p=np.zeros((1,12))
    for j,v in enumerate(reversed(it.F)):
        p[0]+=v
        p=np.vstack([np.zeros((1,12)),p]) if j%2==0 else np.vstack([p,np.zeros((1,12))])-np.vstack([np.zeros((1,12)),p])
    p[0]+=it.y_old
    rr=[]; lo,hi=min(it.y_old[1],p[:,1].sum()),max(it.y_old[1],p[:,1].sum())
    for k in knots[(knots>lo)&(knots<hi)]:
        c=p[:,1].copy(); c[0]-=k
        for z in poly.polyroots(c):
            if abs(z.imag)<1e-9 and 1e-8<z.real<1-1e-8: rr.append(float(z.real))
    nodes=np.unique(np.r_[it.t_old,it.t_old+np.array(rr)*it.h,it.t])
    for t0,t1 in zip(nodes[:-1],nodes[1:]):
        x0=(t0-it.t_old)/it.h; h=(t1-t0)/it.h
        q=np.array([sum(p[k]*comb(k,j)*x0**(k-j)*h**j for k in range(j,8)) for j in range(8)])
        ts.append((t0,t1)); ps.append(q)
ts=np.array(ts); ts[0,0]=0.0; ts[-1,1]=T
np.savez_compressed(os.path.join(DD,f'r31_{tag}_witness.npz'),times=ts,poly=np.array(ps),C=C,Cp=Cp,L=L,G=G,Gr=Gr,R=R,Vs=Vs,T=T,y0=y0)
print(tag,'witness steps',len(ts),'period',T,'numerical return defect',s.y[:3,-1]-y0,'u range',s.y[1].min(),s.y[1].max(),flush=True)
