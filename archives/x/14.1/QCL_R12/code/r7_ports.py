"""Scalar effective-mode transfer with complex planar dispersion in core.
Not 3D vector mode matching. Time convention exp(-i omega t)."""
import json,itertools,numpy as np
from scipy.constants import c,epsilon_0
from scipy.optimize import root
from scipy.integrate import quad
from r3 import D
from r5_ports import W,TACT,NR,NB,LZ

def beta(f,sigma,tau,g):
 om=2*np.pi*f;k0=om/c;ed=(NR-1j*100*g/(2*k0))**2;em=1+1j*sigma/(epsilon_0*om*(1-1j*om*tau));t=TACT
 def fun(z):
  u=complex(*z);kd=np.lib.scimath.sqrt(u)/t;km=np.lib.scimath.sqrt(kd*kd+(ed-em)*k0*k0);r=t*(kd*np.tanh(kd*t/2)/ed+km/em);return [r.real,r.imag]
 a=-2*ed*t*np.lib.scimath.sqrt((ed-em)*k0*k0)/em;s=root(fun,[a.real,a.imag],tol=1e-10);assert np.linalg.norm(fun(s.x))<1e-8
 return np.lib.scimath.sqrt(ed*k0*k0+complex(*s.x)/t**2-(np.pi/W)**2)

def mat(q,d):
 z=q*d;a=np.cos(z);b=d*np.sinc(z/np.pi);return np.array([[a,b],[-q*q*b,a]],complex)

def setup(f,sigma,tau,g,d):
 k0=2*np.pi*f/c;ext=np.sqrt((NR*k0)**2-(np.pi/W)**2);qb=np.lib.scimath.sqrt((NB*k0)**2-(np.pi/W)**2);qc=beta(f,sigma,tau,g);segments=[(qb,d),(qc,LZ),(qb,d)];M=np.eye(2,dtype=complex)
 for q,t in segments:M=mat(q,t)@M
 return ext,segments,M

def scattering(f,sigma,tau,g,d):
 b,segs,M=setup(f,sigma,tau,g,d);v=np.array([1,1j*b]);w=np.array([1,-1j*b]);r,t=np.linalg.solve(np.column_stack([M@w,-v]),-M@v);u=v+r*w;loss=0.
 for q,a in segs:
  integ=quad(lambda x:abs((mat(q,x)@u)[0])**2,0,a,epsabs=1e-14)[0];loss+=(q*q).imag*integ/b;u=mat(q,a)@u
 return dict(R=abs(r)**2,T=abs(t)**2,loss=loss,balance=float(abs(abs(r)**2+abs(t)**2+loss-1)),det_error=float(abs(np.linalg.det(M)-1)))

def run(sigma,tau,d):
 def det(z):
  f,g=z;b,segs,M=setup(f*1e12,sigma,tau,g,d);y=(M@np.array([1,-1j*b]));w=y[1]/b-1j*y[0];return [w.real,w.imag]
 f0=4.04682;roots=[]
 for fstart in [4.02,4.04682,4.09]:
  for gstart in [35.,60.,90.]:
   try:
    z=root(det,[fstart,gstart],tol=1e-10);err=np.linalg.norm(det(z.x));
    if err<1e-7 and z.x[1]>0 and abs(z.x[0]-f0)<.15:roots.append((z,err))
   except Exception:pass
 assert roots
 z,err=min(roots,key=lambda a:abs(a[0].x[0]-f0))
 f,g=z.x;passive=scattering(f*1e12,sigma,tau,0,d);assert passive['balance']<1e-9 and passive['loss']>=0
 # threshold net core gain and outgoing mirror condition verified independently
 b,segs,M=setup(f*1e12,sigma,tau,g,d);u=np.array([1,-1j*b]);net=0.
 for q,a in segs:
  integ=quad(lambda x:abs((mat(q,x)@u)[0])**2,0,a,epsabs=1e-12)[0];net+=(q*q).imag*integ/b;u=mat(q,a)@u
 closure=abs(1+abs(u[0])**2+net);assert closure<1e-7
 return dict(sigma_Sm=sigma,tau_fs=tau*1e15,barrier_um=d*1e6,f_THz=float(f),threshold_material_gain_cm=float(g),passive=passive,outgoing_defect=float(err),outgoing_power_defect=float(closure))
if __name__=='__main__':
 rows=[]
 for s,t,d in itertools.product([1e7,2e7,4.1e7],[10e-15,30e-15,50e-15],[2e-6,4e-6,6e-6]):
  try:r=run(s,t,d);rows.append(r);print(r,flush=True)
  except Exception as ex:rows.append(dict(sigma_Sm=s,tau_fs=t*1e15,barrier_um=d*1e6,error=repr(ex)));print(rows[-1],flush=True)
 (D/'r7_ports.json').write_text(json.dumps(rows,indent=2))
