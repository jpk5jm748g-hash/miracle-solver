"""V10: local floating-point Fourier Maxwell and spectral-positivity diagnostics.
No physical apparatus or complete QED simulated. Natural units."""
from pathlib import Path
import json, platform
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
P=Path(__file__).resolve().parent

def maxwell(L,N):
    k=2*np.pi*np.fft.fftfreq(N,d=L/N)
    K=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1); r=np.linalg.norm(K,axis=-1)
    mask=(r>=1)&(r<=2); kh=K/np.where(r>0,r,1)[...,None]
    pe=(np.array([1.,0.,0.])-kh*kh[...,0,None])*mask[...,None]
    lam=float(np.sum(pe[...,0])/L**3)
    w=np.exp(-.5*((r-1.5)/.25)**2-.5*(K[...,0]**2+K[...,1]**2)/.5**2)*mask
    out={}
    for label,coeff in [('extremizer',pe),('gaussian',w[...,None]*pe)]:
        coeff=coeff*np.sqrt(2/np.sum(coeff**2)); energy0=np.sum(coeff**2)/2
        rec=[]; all_energy=[]; all_div=[]; all_imag=[]
        for t in [0.,.25,.5,1.,2.]:
            Eh=coeff*np.cos(r*t)[...,None]; Bh=-1j*np.cross(kh,coeff)*np.sin(r*t)[...,None]
            E=np.fft.ifftn(Eh,axes=(0,1,2))*N**3/L**1.5; B=np.fft.ifftn(Bh,axes=(0,1,2))*N**3/L**1.5
            all_imag.append(max(np.max(abs(E.imag)),np.max(abs(B.imag)))); E=E.real;B=B.real
            en=.5*(L/N)**3*np.sum(E*E+B*B); all_energy.append(abs(en-energy0))
            all_div.append(max(np.max(abs(np.sum(K*Eh,axis=-1))),np.max(abs(np.sum(K*Bh,axis=-1)))))
            E2=np.sum(E*E,axis=-1); B2=np.sum(B*B,axis=-1); EB=np.sum(E*B,axis=-1)
            Estar=np.sqrt(np.maximum(0,(np.hypot(E2-B2,2*EB)+E2-B2)/2))
            rec.append(dict(t=t,energy=float(en),electric_like_at_origin=float(Estar[0,0,0]),electric_like_max=float(Estar.max()),electric_max=float(np.sqrt(E2.max())),magnetic_at_origin=float(np.linalg.norm(B[0,0,0]))))
        out[label]=dict(samples=rec,peak_bound_ratio=rec[0]['electric_like_at_origin']**2/(2*lam),energy_residual=float(max(all_energy)),divergence_fourier_residual=float(max(all_div)),imaginary_residual=float(max(all_imag)))
    return dict(L=L,N=N,modes=int(mask.sum()),lambda_discrete=lam,lambda_R3=7/(9*np.pi**2),**out)

def positivity(q=6.,m=1.):
    def pol(x,n=0):
        a=lambda t:t*(1-t); c=q*q/(2*np.pi**2)
        if n==0:return c*quad(lambda t:a(t)*np.log1p(x*a(t)/m**2),0,1,epsabs=1e-12)[0]
        if n==1:return c*quad(lambda t:a(t)**2/(m*m+x*a(t)),0,1,epsabs=1e-12)[0]
        return -c*quad(lambda t:a(t)**3/(m*m+x*a(t))**2,0,1,epsabs=1e-12)[0]
    L=brentq(lambda x:pol(x)-1,1e-10,1e5)
    xs=L*np.array([.8,.85,.9]); g=np.array([1/(1-pol(x)) for x in xs]); violation=g[0]-2*g[1]+g[2]
    p,dp,ddp=pol(xs[1]),pol(xs[1],1),pol(xs[1],2)
    assert violation>0
    s=np.array([.2,2.,8.]);v=np.array([.1,.2,.4]);z=np.array([.3,.8,2.,5.]); h=1/(z[:,None]+s[None,:]); M=(h*v)@h.T; W=(h*(v*s))@h.T
    return dict(q=q,m=m,Landau_x=L,three_x=xs.tolist(),three_G=g.tolist(),positive_second_difference=float(violation),min_uniform_three_point_error=float(violation/4),curvature_at_mid=(2*dp*dp+(1-p)*ddp)/(1-p)**3,comparator_min_eigenvalues=[float(np.linalg.eigvalsh(M).min()),float(np.linalg.eigvalsh(W).min())])

def main():
    from spatial_v10 import spatial
    mw=[maxwell(L,N) for L,N in [(16,24),(24,32),(32,40),(48,48)]]
    assert max(x['extremizer']['energy_residual'] for x in mw)<1e-12
    assert max(abs(x['extremizer']['peak_bound_ratio']-1) for x in mw)<1e-12
    print('Maxwell PASS',[(x['L'],x['modes'],x['lambda_discrete'],x['gaussian']['peak_bound_ratio']) for x in mw],flush=True)
    sp=[]
    for n,dt in [(3,.025),(4,.025),(5,.025),(5,.0125)]:
        r=spatial(n,dt,a=6/n,T=.5);sp.append(r);print('Lattice',r,flush=True)
    spec=positivity();print('Positivity',spec,flush=True)
    out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),scope='Free Maxwell exact Fourier evolution on finite tori, fixed-regulator unrenormalized coupled Wilson sea with instantaneous occupation only, one-loop positivity diagnostic. No apparatus, interval, continuum nonlinear or full QED claim.',maxwell=mw,spatial=sp,spectral=spec)
    (P/'results_v10.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS',flush=True)
if __name__=='__main__':main()
