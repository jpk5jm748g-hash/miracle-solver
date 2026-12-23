#!/usr/bin/env python3
"""Independent midpoint-product check; analytic time-discretization bound, float linear algebra."""
import numpy as np,json
from pathlib import Path
P=Path(__file__).resolve().parent;p=json.loads((P/'physical_gate.json').read_text());t=p['t_ns'];g=2*np.pi*p['g_peak_parameter_MHz']*1e-3;d=2*np.pi*p['detuning_MHz']*1e-3;s=p['shape'];al=-2*np.pi*.25;N=32768;h=t/N;x=(np.arange(N)+.5)/N;z=np.sin(np.pi*x)**2;gs=g*z*(1+s*z)
D=[np.diag([d,0.]),np.diag([2*d+al,d,al])];X=[np.array([[0.,1.],[1.,0.]]),np.array([[0.,np.sqrt(2),0.],[np.sqrt(2),0.,np.sqrt(2)],[0.,np.sqrt(2),0.]])];Us=[];bounds=[];res=[]
for A,B in zip(D,X):
 H=A+gs[:,None,None]*B;ev,V=np.linalg.eigh(H);E=(V*np.exp(-1j*h*ev)[:,None,:])@V.transpose(0,2,1);u=np.eye(len(A),dtype=complex)
 for e in E:u=e@u
 Us.append(u);bn=np.linalg.norm(B,2);M0=np.linalg.norm(A,2)+bn*g*(1+abs(s));M1=bn*g*np.pi/t*(1+2*abs(s));M2=bn*g*(2*np.pi**2/t**2*(1+2*abs(s))+2*abs(s)*(np.pi/t)**2);bounds.append(t*h*h*(M2/24+M0*M1/6));res.append(float(np.max(abs(u.conj().T@u-np.eye(len(A))))))
U1,U2=Us;p10=np.exp(-1j*np.angle(U1[0,0]));p01=np.exp(-1j*np.angle(U1[1,1]));u=U2[:,1];err=max(np.linalg.norm(np.diag([p10,p01])@U1-np.eye(2),2),np.sqrt(abs(u[0])**2+abs(u[2])**2+abs(p10*p01*u[1]+1)**2));# phases fixed by computed midpoint, exact error <= computed norm + exact propagation difference.
resj=dict(steps=N,midpoint_corrected_isometry_norm=float(err),time_discretization_bound=max(bounds),float_unitarity_residual=max(res),model_half_diamond_estimate_with_discretization=float(err+max(bounds)+p['markov_half_diamond_upper']),note='Analytic bound for exact midpoint exponentials; float eigensolver and roundoff not interval enclosed.')
(P/'gate_midpoint.json').write_text(json.dumps(resj,indent=2));print(resj)
