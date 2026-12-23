"""Finite-size independent numerical consistency audits for V138.
Analytical V138 claims are proved in V138_ADDITION.tex; simulations do NOT
prove positive-g infinite-time Drude/DC/Fourier properties or measure bounds.
"""
from pathlib import Path
import json, math
import numpy as np


def graph(n, twisted):
    verts = [(i,j,k) for i in range(n) for j in range(n) for k in range(n)]
    d = {v:i for i,v in enumerate(verts)}
    s = np.array([d[((i+1)%n, (-j)%n if (twisted and i==n-1) else j,k)] for i,j,k in verts],dtype=int)
    edges = np.array([(d[(i,j,k)],s[d[(i,j,k)]]) for i,j,k in verts]+[(d[(i,j,k)],d[(i,(j+1)%n,k)]) for i,j,k in verts]+[(d[(i,j,k)],d[(i,j,(k+1)%n)]) for i,j,k in verts],dtype=int)
    ii=np.array([i for i,j,k in verts])
    return edges,s,ii


def hamiltonian(q,p,edges,nu,om,g):
    d=q[edges[:,1]]-q[edges[:,0]]
    return (np.dot(p,p)+nu**2*np.dot(q,q))/2+om**2*np.dot(d,d)/2+g*np.dot(d*d,d*d)/4


def force(q,edges,nu,om,g):
    d=q[edges[:,1]]-q[edges[:,0]]
    W=om**2*d+g*d**3
    df=nu**2*q.copy()
    np.add.at(df,edges[:,0],-W)
    np.add.at(df,edges[:,1],W)
    return -df


def current(q,p,s,om,g):
    d=q[s]-q
    return -float(np.dot(p+p[s],om**2*d+g*d**3))/(2*np.sqrt(len(q)))


rng=np.random.default_rng(20261024)
counts={key:0 for key in ('Hamiltonian_product','force_CM_split','physical_current_split','coherent_force','coherent_flux','nonzero_b0','relative_isometry','CM_disk_invariance','relative_packing')} 
err={key:0. for key in counts}
for n in (3,6,9):
    for twisted in (False,True):
        edges,s,ii=graph(n,twisted)
        V=n**3
        assert len(edges)==3*V
        ph=2*np.pi*ii/3
        for nu,om,g,a in ((1.05,.75,.15,.4),(1.2,1.3,.65,.6),(.85,1.4,1.1,.8)):
            for t in range(12):
                A=rng.uniform(a,2*a); B=rng.uniform(-a/2,a/2)
                theta=math.atan2(B,A);r=math.hypot(A,B)
                w=math.sqrt(nu**2+3*om**2+27*g*r*r/4)
                u=r*np.cos(ph+theta); v=-r*w*np.sin(ph+theta)
                # Coherent vectors are exactly in the codimension-two relative plane.
                assert abs(u.sum())<1e-10 and abs(v.sum())<1e-10
                cQ=rng.uniform(-1.5,1.5);cP=rng.uniform(-2,2)
                q=u+cQ/math.sqrt(V);p=v+cP/math.sqrt(V)
                Hfull=hamiltonian(q,p,edges,nu,om,g)
                Hsplit=hamiltonian(u,v,edges,nu,om,g)+(cP*cP+nu*nu*cQ*cQ)/2
                dif=abs(Hfull-Hsplit)/max(1,abs(Hfull))
                assert dif<2e-13
                counts['Hamiltonian_product']+=1;err['Hamiltonian_product']=max(err['Hamiltonian_product'],dif)
                fres=force(q,edges,nu,om,g)
                fs=force(u,edges,nu,om,g)-nu*nu*cQ/math.sqrt(V)
                dif=float(np.max(abs(fres-fs)))
                assert dif<5e-11
                counts['force_CM_split']+=1;err['force_CM_split']=max(err['force_CM_split'],dif)
                zcurr=current(q,p,s,om,g)
                jrel=current(u,v,s,om,g)
                d=u[s]-u
                b0=-float(np.mean(om*om*d+g*d**3))
                dif=abs(zcurr-jrel-cP*b0)
                assert dif<1e-10
                counts['physical_current_split']+=1;err['physical_current_split']=max(err['physical_current_split'],dif)
                foc=force(u,edges,nu,om,g)
                dif=float(np.max(abs(foc+w*w*u)))
                assert dif<1e-10
                counts['coherent_force']+=1;err['coherent_force']=max(err['coherent_force'],dif)
                jformula=-math.sqrt(V)*math.sqrt(3)/4*w*r*r*(om*om+9*g*r*r/4)
                dif=abs(jrel-jformula)
                assert dif<1e-10
                counts['coherent_flux']+=1;err['coherent_flux']=max(err['coherent_flux'],dif)
                bformula=3*math.sqrt(3)/4*g*r**3*math.sin(3*theta)
                dif=abs(b0-bformula)
                assert dif<1e-10
                counts['nonzero_b0']+=1;err['nonzero_b0']=max(err['nonzero_b0'],dif)
                A2=rng.uniform(a,2*a);B2=rng.uniform(-a/2,a/2)
                u2=A2*np.cos(ph)-B2*np.sin(ph)
                iso=(V/2)*((A-A2)**2+(B-B2)**2)
                dif=abs(float(np.dot(u-u2,u-u2))-iso)
                assert dif<1e-10
                counts['relative_isometry']+=1;err['relative_isometry']=max(err['relative_isometry'],dif)
                R=rng.uniform(.05,2)
                # Canonical oscillator rotation preserves its exact energy disk.
                xx=rng.normal(size=2);xx=xx/np.linalg.norm(xx)*rng.uniform(0,R)
                cP2=xx[0];cQ2=xx[1]/nu
                tm=rng.uniform(-10,10)
                Pn=cP2*math.cos(nu*tm)-nu*cQ2*math.sin(nu*tm)
                Qn=cQ2*math.cos(nu*tm)+cP2/nu*math.sin(nu*tm)
                dif=abs((Pn*Pn+nu*nu*Qn*Qn)-(cP2*cP2+nu*nu*cQ2*cQ2))
                assert dif<1e-12
                counts['CM_disk_invariance']+=1;err['CM_disk_invariance']=max(err['CM_disk_invariance'],dif)
            for frac in (.02,.03,.06):
                delt=min(frac*a,a*math.sqrt(V/2)/8)
                h=4*delt/math.sqrt(V/2)
                m=math.floor(a/h)
                assert m*m+1e-12 >= a*a*V/(128*delt*delt)
                counts['relative_packing']+=1

result={
    'version':'V138',
    'N_tested':[3,6,9],
    'graph_topologies':['periodic T3','longitudinal reflected Möbius seam'],
    'couplings_tested':[.15,.65,1.1],
    'checks':counts,
    'total_checks':sum(counts.values()),
    'maximum_absolute_errors':err,
    'CM_nonzero_positive_g_verified':True,
    'closed_only_finite_volume_theorems':True,
    'fixed_g_thermodynamic_Drude_zero':'OPEN',
    'finite_positive_bulk_DC':'OPEN',
    'nonlinear_3D_Fourier_hydrodynamics':'OPEN',
    'status':'PASS'}
Path(__file__).with_name('V138_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
