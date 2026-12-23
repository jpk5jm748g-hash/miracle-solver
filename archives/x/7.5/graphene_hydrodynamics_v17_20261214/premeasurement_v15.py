"""V15: normalized lattice shell FFT checks and exact contact certificates.
No external solver, no experimental data. FFT results are finite-grid estimates.
"""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import simpson

OUT=Path(__file__).resolve().parent

def energy(n):
    k=2*np.pi*np.arange(n)/n
    return np.abs(1+np.exp(1j*k[:,None])+np.exp(1j*k[None,:]))

def check_fft():
    n=5; E=energy(n); err=0.; tests=0
    for t in (0.,.13,1.7,4.2):
        for s in itertools.product((1,-1),repeat=4):
            p=[np.exp(1j*t*b*E) for b in s]
            a=[np.fft.fft2(x)/n**2 for x in p]
            fft=np.sum(a[0]*a[1]*np.conj(a[2]*a[3]))
            idx=np.indices((n,n,n,n,n,n)); i,j,k,l,m,o=idx
            direct=np.mean(p[0][i,j]*p[1][k,l]*np.conj(p[2][m,o]*p[3][(i+k-m)%n,(j+l-o)%n]))
            err=max(err,float(abs(fft-direct))); tests+=1
    assert err<2e-14
    return {'tests':tests,'max_abs_error':err}

def shell(n):
    # fixed finite Fourier time grid, Gaussian tail strongly damped for d>=.125
    E=energy(n); dt=.0625; ts=np.arange(0,48+dt/2,dt)
    data=[]; max_parseval=0.
    for t in ts:
        a=np.fft.fft2(np.exp(1j*t*E))/n**2
        b=np.fft.fft2(np.exp(-1j*t*E))/n**2
        max_parseval=max(max_parseval,abs(float(np.sum(abs(a)**2))-1))
        aa=a*a; ab=a*b; bb=b*b
        data.append([np.vdot(aa,aa).real,np.vdot(ab,aa).real,np.vdot(ab,ab).real,np.vdot(bb,aa).real])
    data=np.array(data)
    assert max_parseval<2e-14
    rows=[]
    for d in (.5,.25,.125):
        g=simpson(data*np.exp(-(d*ts[:,None]/2)**2),x=ts,axis=0)/np.pi
        assert np.min(g)>-1e-5
        rows.append({'gaussian_width':d,'++++':float(g[0]),'+++-':float(g[1]),'+-+-':float(g[2]),'++--':float(g[3])})
    return {'n':n,'time_step':dt,'time_max':48.,'parseval_error':max_parseval,'rows':rows}

def contact():
    # Exact two-stream length-one slab, T=sqrt(kappa)*(u_plus-u_minus).
    # Boundary maps [[r,c],[c,r]], c=1-r. Error equation source T* j.
    count=0; worst=F(0); smallest=None
    for c0,c1,K,g0,g1,j in itertools.product((F(1),F(1,2),F(1,7)),(F(1),F(2,3),F(1,9)),(F(1),F(2),F(3)),(F(0),F(1,5)),(F(-1,3),F(0)),(F(-2,7),F(0),F(1,4))):
        kap=K*K; r0=1-c0; r1=1-c1
        D=(g0-g1+K*j)/(kap+1/c0+1/c1-1)
        y0=g0-D/c0; slope=-kap*D+K*j; y1=y0+slope+D
        x0=y0+D; x1=y1-D
        assert x0==r0*y0+c0*g0 and x1==r1*y1+c1*g1
        z0=c0*y0+r0*g0; z1=c1*y1+r1*g1
        te=K*D
        slack=g0*g0+g1*g1+j*j/2-(2*(te-j/2)**2+z0*z0+z1*z1)
        assert slack>=0
        # Green identity is exact before applying contact passivity.
        assert kap*D*D+(y0*y0+y1*y1-x0*x0-x1*x1)/2==te*j
        assert slack==y0*y0+y1*y1+g0*g0+g1*g1-x0*x0-x1*x1-z0*z0-z1*z1
        worst=max(worst,slack); smallest=slack if smallest is None else min(smallest,slack); count+=1
    return {'rational_cases':count,'min_slack':str(smallest),'max_slack':str(worst)}

if __name__=='__main__':
    res={'model':'nearest-neighbor honeycomb t=1; normalized Haar measure; no physical rate normalization', 'fft_identity':check_fft(),'shell_estimates':[shell(n) for n in (48,96,192)],'contact':contact()}
    (OUT/'premeasurement_v15.json').write_text(json.dumps(res,indent=2)+'\n')
    print(json.dumps(res,indent=2))
