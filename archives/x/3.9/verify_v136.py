"""Independent numerical checks of the explicit V136 local inequalities.
The theorems use exact analytic bounds; these tests do NOT certify
thermodynamic or long-time conclusions.
"""
from pathlib import Path
import json, math
import numpy as np

def make_graph(n,twist):
    verts=[(i,j,k) for i in range(n) for j in range(n) for k in range(n)]
    idx={x:i for i,x in enumerate(verts)}
    S=np.array([idx[((i+1)%n,(-j)%n if twist and i==n-1 else j,k)] for i,j,k in verts], dtype=np.int64)
    edges=[]
    for i,j,k in verts:
        v=idx[(i,j,k)]
        edges += [(v,S[v]),(v,idx[(i,(j+1)%n,k)]),(v,idx[(i,j,(k+1)%n)])]
    return np.array(edges,dtype=np.int64),S,np.array([i for i,j,k in verts])

def current_and_grad(q,p,succ,om,g):
    V=len(q)
    r=q[succ]-q
    W=om**2*r+g*r**3
    Wp=om**2+3*g*r**2
    b= p+p[succ]
    j=-np.dot(b,W)/(2*np.sqrt(V))
    inv=np.empty_like(succ);inv[succ]=np.arange(V)
    gp=-(W+W[inv])/(2*np.sqrt(V))
    gq=np.zeros(V)
    np.add.at(gq,np.arange(V), b*Wp/(2*np.sqrt(V)))
    np.add.at(gq,succ, -b*Wp/(2*np.sqrt(V)))
    return float(j), np.concatenate([gq,gp])

def energy(q,p,edge,nu,om,g):
    r=q[edge[:,1]]-q[edge[:,0]]
    return (np.dot(p,p)+nu**2*np.dot(q,q))/2 + np.sum(om**2*r*r/2+g*r**4/4)

rng=np.random.default_rng(221036)
max_flux=0.
max_force=0.
max_gradient_overshoot=0.
max_energy_overshoot=0.
max_fd=0.
count=0
for n in (3,6):
 for twist in (False,True):
  edges,succ,imodes=make_graph(n,twist)
  V=n**3
  assert len(edges)==3*V
  for a,nu,om,g in ((.3,1.1,.8,.17),(.6,1.2,1.3,.6),(1.,.9,1.5,1.1)):
   w=math.sqrt(nu**2+3*om**2+27*g*a*a/4)
   Jstar=math.sqrt(V)*math.sqrt(3)*w*a*a*(om**2+9*g*a*a/4)/4
   B=a+1;Q=a*w+1
   A=2*om**2*B+8*g*B**3
   Aprime=om**2+12*g*B**2
   J1=math.hypot(A,2*Q*Aprime)
   L=max(1,nu**2+12*om**2+144*g*B**2)
   Emax=(a*w*math.sqrt(V)+1)**2/2+nu**2*(a*math.sqrt(V)+1)**2/2+3*V*(2*om**2*B**2+4*g*B**4)
   for theta in np.linspace(0,2*math.pi,15,endpoint=False):
    q0=a*np.cos(theta+2*np.pi*imodes/3)
    p0=-a*w*np.sin(theta+2*np.pi*imodes/3)
    r=q0[edges[:,1]]-q0[edges[:,0]]
    force=om**2*r+g*r**3
    gradU=nu**2*q0.copy()
    np.add.at(gradU,edges[:,0],-force)
    np.add.at(gradU,edges[:,1],force)
    max_force=max(max_force,float(np.max(np.abs(gradU-w*w*q0))))
    j,grad=current_and_grad(q0,p0,succ,om,g)
    max_flux=max(max_flux,abs(j+Jstar))
    assert abs(j+Jstar)<1e-8
    assert np.max(np.abs(gradU-w*w*q0))<1e-8
    for znoise in (0.,.08,.2):
     v=rng.normal(size=2*V)
     v=v/np.linalg.norm(v) if znoise else v*0
     q=q0+znoise*v[:V]
     p=p0+znoise*v[V:]
     jv,gj=current_and_grad(q,p,succ,om,g)
     norm=np.linalg.norm(gj)
     max_gradient_overshoot=max(max_gradient_overshoot,float(norm-J1))
     assert norm<=J1+1e-12
     ee=energy(q,p,edges,nu,om,g)
     max_energy_overshoot=max(max_energy_overshoot,float(ee-Emax))
     assert ee<=Emax+1e-12
     dr=q[edges[:,1]]-q[edges[:,0]]
     ww=om**2+3*g*dr*dr
     row_weight_sum=np.zeros(V)
     np.add.at(row_weight_sum,edges[:,0],ww)
     np.add.at(row_weight_sum,edges[:,1],ww)
     # Inf-norm of Hessian is bounded by nu^2+2(max weighted degree).
     hess_inf=nu**2+2*max(row_weight_sum)
     assert hess_inf<=L+1e-10
     # Directional derivative of current agrees with the original j formula.
     direction=rng.normal(size=2*V);direction/=np.linalg.norm(direction)
     step=1e-5
     jp=current_and_grad(q+step*direction[:V],p+step*direction[V:],succ,om,g)[0]
     jm=current_and_grad(q-step*direction[:V],p-step*direction[V:],succ,om,g)[0]
     fd=(jp-jm)/(2*step)
     max_fd=max(max_fd,abs(fd-np.dot(gj,direction)))
     assert abs(fd-np.dot(gj,direction))<1e-5
     count+=1

report={
 'check':'V136 original-graph coherent orbit, Hamiltonian force, true-current derivative, flow/current local bounds and Gibbs energy majorant',
 'independent_local_checks': count,
 'both_graph_topologies':True,
 'N_values':[3,6],
 'g_values':[.17,.6,1.1],
 'max_orbit_force_residual':max_force,
 'max_orbit_current_error':max_flux,
 'max_directional_gradient_error':max_fd,
 'max_gradient_inequality_violation':max(0.,max_gradient_overshoot),
 'max_energy_inequality_violation':max(0.,max_energy_overshoot),
 'status':'PASS',
 'original_fixed_g_Drude_zero':'OPEN',
 'original_fixed_g_DC_positive_finite':'OPEN',
 'full_nonlin_3D_Fourier':'OPEN'
}
Path(__file__).with_name('V136_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
