#!/usr/bin/env python3
"""Finite-box grounded-Dirichlet Poisson solve for TWO opposite proton positions.
A single electrostatic BVP includes proton sources and boundary conditions.
Continuous point charges are approximated by trilinear conservative grid deposition.
No Maxwell retardation/conductor current or quantum proton dynamics here.
"""
import os,sys,json,time
import numpy as np
from scipy.fft import dstn,idstn
from scipy.ndimage import map_coordinates
from scipy.special import j1, jn_zeros
from numpy.polynomial.legendre import leggauss
from pathlib import Path
ROOT=Path(__file__).resolve().parent
L=30.; R=20.;s=1.

def sample_torus(nr=26,np_=56,nt=160):
    nodes,weights=leggauss(nr)
    r=(nodes+1)/2;wr=weights/2
    phi=2*np.pi*np.arange(np_)/np_;theta=2*np.pi*np.arange(nt)/nt
    rr=r[:,None,None];pp=phi[None,:,None];tt=theta[None,None,:]
    rho=R+rr*np.cos(pp-tt/2)
    xyz=[rho*np.cos(tt),rho*np.sin(tt),rr*np.sin(pp-tt/2)]
    g2=j1(jn_zeros(1,1)[0]*rr)**2*np.cos(pp)**2
    norm=np.pi*np.dot(wr*r,j1(jn_zeros(1,1)[0]*r)**2)
    w=(wr*r)[:,None,None]*(2*np.pi/np_)/(norm*nt)
    return xyz,g2,w,theta
xyz,g2,w,theta=sample_torus()

def integrate_coeff(pot,k):
    return complex(np.sum(w*g2*pot*np.exp(-1j*k*theta[None,None,:])))
free=-(1/np.sqrt((xyz[0]-s)**2+xyz[1]**2+xyz[2]**2)-1/np.sqrt((xyz[0]+s)**2+xyz[1]**2+xyz[2]**2))
cfree=[integrate_coeff(free,k) for k in (1,3)]
print('free verification',cfree,flush=True)

def solve(N):
    t=time.time()
    h=2*L/(N+1)
    rhs=np.zeros((N,N,N),float)
    for x,sign in [(s,1),(-s,-1)]:
        coord=(x+L)/h-1 # 0-index interior node location
        j=int(np.floor(coord));tfrac=coord-j
        yloc=(L/h)-1
        iy=int(np.floor(yloc));sy=yloc-iy
        for dx in (0,1):
          for dy in (0,1):
            for dz in (0,1):
              wt=(tfrac if dx else (1-tfrac))*(sy if dy else (1-sy))*(sy if dz else (1-sy))
              rhs[j+dx,iy+dy,iy+dz]+=sign*4*np.pi*wt/h**3
    rhat=dstn(rhs,type=1,norm='ortho')
    kk=np.arange(1,N+1)
    eig=2/h**2*(3-np.cos(np.pi*kk[:,None,None]/(N+1))-
                   np.cos(np.pi*kk[None,:,None]/(N+1))-
                   np.cos(np.pi*kk[None,None,:]/(N+1)))
    rhat/=eig
    del eig,rhs
    # electron e- potential energy relative to EC has a negative sign
    field=-idstn(rhat,type=1,norm='ortho')
    coords=[(a+L)/h-1 for a in xyz]
    vals=map_coordinates(field,coords,order=1,mode='constant',cval=np.nan)
    coeff=[integrate_coeff(vals,k) for k in (1,3)]
    allcoeff={str(k):[integrate_coeff(vals,k).real, integrate_coeff(vals,k).imag] for k in range(-10,11)}
    times=time.time()-t
    result={'N':N,'h_over_a':h,'c1_real':coeff[0].real,'c1_imag':coeff[0].imag,'c3_real':coeff[1].real,'c3_imag':coeff[1].imag,
            'free_c1':cfree[0].real,'free_c3':cfree[1].real,'relative_c1_to_free':coeff[0].real/cfree[0].real, 'all_coeffs':allcoeff,'run_seconds':times}
    print(result,flush=True)
    return result
if __name__=='__main__':
    dims=[int(arg) for arg in sys.argv[1:]] or [96,160,256]
    runs=[solve(n) for n in dims]
    (ROOT/'box_poisson.json').write_text(json.dumps({'method':'7-point centered Dirichlet Poisson 3D cubic box; CIC charge deposition + trilinear field sampling; convergence is indicative, not certified; same boundary for both source states', 'source_box_halfwidth_a':L,'R_over_a':R,'s_over_a':s,'free_quadrature':{'c1':cfree[0].real,'c3':cfree[1].real},'runs':runs},indent=2))
