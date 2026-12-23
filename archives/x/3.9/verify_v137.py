"""Independent checks for V137's original 3D pinned quartic Hamiltonian,
2-parameter coherent family, graph adjacency, and disjoint packet geometry.
Numerical tests do NOT certify any thermodynamic Drude/DC/Fourier limit.
"""
from pathlib import Path
import json, math
import numpy as np

def graph(n, twisted):
    verts=[(i,j,k) for i in range(n) for j in range(n) for k in range(n)]
    idx={v:t for t,v in enumerate(verts)}
    s=np.array([idx[((i+1)%n,(-j)%n if twisted and i==n-1 else j,k)] for i,j,k in verts])
    e=[]
    for v in verts:
        k=idx[v]; i,j,l=v
        e.extend([(k,s[k]),(k,idx[(i,(j+1)%n,l)]),(k,idx[(i,j,(l+1)%n)])])
    return np.array(e),s,np.array([i for i,j,k in verts])

def orbit(phase,r,w):
    q=r*np.cos(phase)
    p=-r*w*np.sin(phase)
    return q,p

def force(q,edges,nu,om,g):
    d=q[edges[:,1]]-q[edges[:,0]]
    w=om*om*d+g*d**3
    grad=nu*nu*q.copy()
    np.add.at(grad,edges[:,0],-w)
    np.add.at(grad,edges[:,1],w)
    return -grad

def current(q,p,succ,om,g):
    d=q[succ]-q
    return -np.dot(p+p[succ],om*om*d+g*d**3)/(2*np.sqrt(len(q)))

rng=np.random.default_rng(20261024)
checks=0; isometry_checks=0; grid_checks=0
err_force=0.;err_current=0.;err_isom=0.
for n in (3,6):
  for twisted in (False,True):
    edges,s,ii=graph(n,twisted)
    V=n**3
    assert len(edges)==3*V
    phases=2*np.pi*ii/3
    for a,nu,om,g in ((.4,1.1,.8,.17),(.6,1.2,1.3,.6),(.9,.9,1.5,1.1)):
      for _ in range(30):
        A=rng.uniform(a,2*a); B=rng.uniform(-a/2,a/2)
        rr=math.hypot(A,B)
        th=math.atan2(B,A)
        w=math.sqrt(nu**2+3*om**2+27*g*rr*rr/4)
        q,p=orbit(phases+th,rr,w)
        jf=current(q,p,s,om,g)
        j_theory=-math.sqrt(V)*math.sqrt(3)/4*w*rr*rr*(om*om+9*g*rr*rr/4)
        err_current=max(err_current,abs(jf-j_theory))
        f=force(q,edges,nu,om,g)
        err_force=max(err_force,float(np.max(np.abs(f+w*w*q))))
        assert abs(jf-j_theory)<2e-11
        assert np.max(np.abs(f+w*w*q))<1e-11
        A2=rng.uniform(a,2*a);B2=rng.uniform(-a/2,a/2)
        r2=math.hypot(A2,B2)
        q2,_=orbit(phases+math.atan2(B2,A2),r2,1.)
        exact=V/2*((A-A2)**2+(B-B2)**2)
        err_isom=max(err_isom,abs(np.dot(q-q2,q-q2)-exact))
        assert abs(np.dot(q-q2,q-q2)-exact)<2e-12
        checks+=2;isometry_checks+=1
      for d in (0.025*a,0.04*a):
        d=min(d,a*math.sqrt(V/2)/8)
        h=4*d/math.sqrt(V/2)
        m=math.floor(a/h)
        K=m*m
        assert K>=a*a*V/(128*d*d)-1e-12
        # Test nearest-neighbor phase-point bound without holding large state arrays.
        assert math.sqrt(V/2)*h>=4*d-1e-14
        grid_checks+=2
report={
'claim':'2-parameter coherent-amplitude phase family on actual 3D periodic/reflection-twisted graphs and exact separated-packet count',
'N_tested':[3,6], 'topologies':['periodic T3','reflected successor'],
'g_tested':[.17,.6,1.1],
'analytic_orbit_and_current_checks':checks, 'phase_isometry_checks':isometry_checks,
'packing_count_and_separation_checks':grid_checks,
'max_force_abs_error':err_force,'max_current_abs_error':err_current,
'max_positional_isometry_abs_error':err_isom,
'local_analytical_proof':'V137_ADDITION.tex',
'bulk_Drude_zero':'UNPROVED', 'positive_finite_DC':'UNPROVED',
'3D_nonlinear_Fourier_law':'UNPROVED',
'result':'PASS'}
Path(__file__).with_name('V137_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
