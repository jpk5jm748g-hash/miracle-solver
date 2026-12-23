"""V17 reproducible diagnostics. Exact fractions for algebra; finite-grid floats
for the honeycomb transfer density and a parity variational benchmark.
No continuum numerical enclosure and no physical viscosity is inferred.
"""
from fractions import Fraction as Q
from pathlib import Path
import json, itertools
import numpy as np
from scipy.special import expit

HERE=Path(__file__).resolve().parent

def exact_checks():
    vals=[Q(-3),Q(-1),Q(-1,2),Q(0),Q(1,3),Q(1),Q(4)]
    n=0
    for a,b,c in itertools.product(vals,repeat=3):
        assert (a*a+b*b)*(1+c*c)-(a+b*c)**2==(a*c-b)**2
        n+=1
    n2=0
    for x,e,g in itertools.product([Q(0),Q(1,10),Q(1,3),Q(1),Q(5)], [Q(1,50),Q(1,4),Q(1),Q(3),Q(8)], [Q(1,100),Q(1,5),Q(1),Q(10)]):
        A=(e-x)**2+g*g; B=(e+x)**2+g*g
        # Omit the common factor gamma/pi.
        k=4*x*x/(A*B)
        ps=1/A+1/B
        assert 0<=k<=2*ps
        assert x/e*(1/A-1/B)==k
        n2+=1
    return {'cauchy_identity_cases':n,'lorentz_positive_kernel_cases':n2}

def honeycomb_grid(nq,nk,ne):
    # Dimensionless nearest-neighbor model, beta=1, mu=0, V=1, spin=2.
    # Midpoint momentum samples and piecewise-constant transfer histograms.
    k=2*np.pi*(np.arange(nk)+0.371)/nk-np.pi
    k1,k2=np.meshgrid(k,k,indexing='ij'); p=np.exp(1j*k1.ravel()); r=np.exp(1j*k2.ravel())
    f=1+p+r; en=np.abs(f); u=f/en
    q=2*np.pi*(np.arange(nq)+0.5)/nq-np.pi
    edges=np.linspace(-6,6,ne+1); es=(edges[:-1]+edges[1:])/2; de=edges[1]-edges[0]
    # Exact Hilbert integral of each constant bin evaluated at bin midpoints.
    hil=np.log(np.abs((es[:,None]-edges[None,:-1])/(es[:,None]-edges[None,1:])))/np.pi
    vals=[]; max_violation=0.; max_identity=0.
    for q1,q2 in itertools.product(q,repeat=2):
        f2=1+p*np.exp(1j*q1)+r*np.exp(1j*q2); en2=np.abs(f2); u2=f2/np.maximum(en2,1e-300)
        phase=np.real(np.conj(u)*u2); h=np.zeros(ne)
        for s,sp in itertools.product((-1,1),repeat=2):
            x=s*en; y=sp*en2; E=y-x; fx=expit(-x); fy=expit(-y)
            d=np.empty_like(E); mask=np.abs(E)>1e-9
            d[mask]=(fx[mask]-fy[mask])/E[mask]
            fm=expit(-(x[~mask]+y[~mask])/2); d[~mask]=fm*(1-fm)
            wt=(1+s*sp*phase)*d/(nk*nk) # spin=2 cancels overlap factor 1/2
            h+=np.histogram(E,edges,weights=wt)[0]/de
        h=(h+h[::-1])/2 # exact inversion symmetry imposed on numerical histogram
        Ht=hil@h; static=1+de*np.sum(h)
        eps=static-np.pi*es*Ht+1j*np.pi*es*h
        B=es*h/(2*np.sinh(es/2))
        direct=np.zeros(ne); ok=h>0
        direct[ok]=B[ok]**2/np.abs(eps[ok])**2
        bound=(h*h+Ht*Ht)/static**2
        max_violation=max(max_violation,float(np.max(direct-bound)))
        max_identity=max(max_identity,float(np.max(np.abs(static-(eps.real+np.pi*es*Ht)))))
        vals.append([de*np.sum(direct),de*np.sum(bound),de*np.sum(h*h),static-1])
    arr=np.array(vals)
    assert max_violation<1e-11
    return {'nq':nq,'nk':nk,'energy_bins':ne,'direct_mass_midpoint':float(np.mean(arr[:,0])), 'local_majorant_midpoint':float(np.mean(arr[:,1])), 'H_norm_sq_midpoint':float(np.mean(arr[:,2])), 'min_static_polarization_abs':float(np.min(arr[:,3])),'max_pointwise_excess':max_violation,'max_dielectric_identity_error':max_identity}

def parity_checks():
    # Abstract finite-dimensional parity Galerkin identity with absorbing trace.
    # These matrices are not a discretization of Coulomb transport.
    rng=np.random.default_rng(17020261214); errs=[]; gaps=[]; n=0
    for dim in [3,6,12,20]:
        for z in [.001,.1,1.]:
            A=rng.normal(size=(dim,dim)); E=A.T@A+z*np.eye(dim)
            A=rng.normal(size=(dim,dim)); O=A.T@A+z*np.eye(dim)
            S=rng.normal(size=(dim,dim)); T=rng.normal(size=(2,dim)); a=rng.normal(size=2)
            M=E+S.T@np.linalg.solve(O,S)+2*T.T@T
            x=np.linalg.solve(M,2*T.T@a); o=-np.linalg.solve(O,S@x); y=2*T@x-a
            energy=x@E@x+o@O@o
            identity=abs(a@a-y@y-2*energy); errs.append(identity)
            for m in [1,dim//2,dim]:
                xm=np.zeros(dim); xm[:m]=np.linalg.solve(M[:m,:m],2*T[:,:m].T@a)
                err=xm-x; normsq=err@M@err
                loss=lambda v:v@E@v+(S@v)@np.linalg.solve(O,S@v)+2*np.linalg.norm(T@v-a)**2
                gaps.append(abs(loss(xm)-loss(x)-normsq))
                assert np.linalg.norm(2*T@err)**2<=2*normsq+1e-9
                n+=1
    assert max(errs)<1e-9 and max(gaps)<1e-9
    return {'models':len(errs),'galerkin_checks':n,'max_power_identity_error':max(errs),'max_energy_gap_error':max(gaps)}

if __name__=='__main__':
    out={'exact':exact_checks(),'transfer_grid':[honeycomb_grid(*p) for p in [(8,48,128),(12,72,192),(16,96,256)]], 'parity':parity_checks(), 'scope':'Dimensionless histogram diagnostic; no rigorous continuum quadrature, physical SI viscosity, Fock-space limit, or device result.'}
    (HERE/'premeasurement_v17.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
