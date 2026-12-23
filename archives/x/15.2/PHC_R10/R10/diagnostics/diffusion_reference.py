import json,sys,platform,importlib.metadata as im
import numpy as np
from skfem import MeshTet, ElementTetP1, Basis, FacetBasis, asm, condense, solve, BilinearForm, LinearForm
from skfem.helpers import dot,grad
print(sys.version,platform.platform(),im.version('scikit-fem'),np.__version__)
# Standard mixed Dirichlet-Neumann manufactured Laplace test.
a=.5
k=2*np.pi*np.sqrt(2)
def exact(x):
    X,Y,Z=x
    return 1-Z+a*np.cos(2*np.pi*X)*np.cos(2*np.pi*Y)*np.sinh(k*(1-Z))/(k*np.cosh(k))
@BilinearForm
def diffusion(u,v,w):
    return dot(grad(u),grad(v))
@LinearForm
def source(v,w):
    return (1+a*np.cos(2*np.pi*w.x[0])*np.cos(2*np.pi*w.x[1]))*v
rows=[]
for n in (6,12,24):
    g=np.linspace(0,1,n+1)
    mesh=MeshTet.init_tensor(g,g,g)
    basis=Basis(mesh,ElementTetP1(),intorder=5)
    bottom=mesh.facets_satisfying(lambda x:np.isclose(x[2],0.))
    top=mesh.facets_satisfying(lambda x:np.isclose(x[2],1.))
    fb=FacetBasis(mesh,ElementTetP1(),facets=bottom,intorder=5)
    A=asm(diffusion,basis);b=asm(source,fb)
    D=basis.get_dofs(facets=top).all()
    u=solve(*condense(A,b,D=D))
    l2=float(np.sqrt(np.sum((basis.interpolate(u)-exact(basis.global_coordinates()))**2*basis.dx)))
    nodal=float(np.max(np.abs(u-exact(basis.doflocs))))
    total=float(b.sum())
    sink=float((b-A@u)[D].sum())
    row=dict(n=n,dofs=int(basis.N),l2=l2,nodal_max=nodal,input_flux=total,output_flux=sink,balance=abs(total-sink))
    assert abs(total-sink)<1e-9 and np.isfinite(l2)
    if rows: assert l2<rows[-1]['l2']
    rows.append(row)
    print('RESULT',json.dumps(row),flush=True)
with open('fem_results.json','w') as f:json.dump(rows,f,indent=2)
print('PASS: public manufactured solution benchmark, not a physical reactor CFD run.')
