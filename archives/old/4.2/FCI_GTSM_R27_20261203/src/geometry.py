#!/usr/bin/env python3
"""Orientable solid-torus boundary and nonorientable Mobius seam geometries."""
import numpy as np
from ed_fci import TX,TY,SZ,orbital

def solid_torus_surface(Lx,Ly,R=3.,r=1.):
    """R>r>0 embeds the 2D electronic torus as the solid-torus boundary."""
    if not R>r>0: raise ValueError('require R>r>0')
    coords=[]
    for y in range(Ly):
        v=2*np.pi*y/Ly
        for x in range(Lx):
            u=2*np.pi*x/Lx
            coords.append(((R+r*np.cos(v))*np.cos(u),
                          (R+r*np.cos(v))*np.sin(u),r*np.sin(v)))
    return np.array(coords)

def mobius_onebody(Lx,Ly,theta_x=0.,mass=-1.,phi=0.):
    """Two-orbital finite-strip QWZ local rule, x-seam reflects transverse y.
    This is a different spatial graph (nonorientable); no Chern assignment.
    Open transverse y boundary; only one cycle has a boundary twist.
    """
    if Lx<3 or Ly<2: raise ValueError('use Lx>=3,Ly>=2')
    n=2*Lx*Ly
    H=np.zeros((n,n),complex)
    for y in range(Ly):
        for x in range(Lx):
            i=orbital(x,y,0,Lx)
            H[i:i+2,i:i+2]+=mass*SZ
            next_x=(x+1)%Lx
            next_y=Ly-1-y if x==Lx-1 else y
            j=orbital(next_x,next_y,0,Lx)
            phase=np.exp(-1j*theta_x) if x==Lx-1 else 1.+0j
            if x==0 and y==0: phase*=np.exp(-1j*phi)
            H[j:j+2,i:i+2]+=phase*TX
            H[i:i+2,j:j+2]+=np.conj(phase)*TX.conj().T
            if y+1<Ly:
                j=orbital(x,y+1,0,Lx)
                H[j:j+2,i:i+2]+=TY
                H[i:i+2,j:j+2]+=TY.conj().T
    return H

def strip_bloch(kx,Ly,mass=-1.):
    """Strip open in y, periodic in x (momentum kx)."""
    sx=np.array([[0,1],[1,0]],complex)
    H=np.zeros((2*Ly,2*Ly),complex)
    for y in range(Ly):
        i=2*y
        H[i:i+2,i:i+2]+=np.sin(kx)*sx+(mass+np.cos(kx))*SZ
        if y+1<Ly:
            j=2*(y+1)
            H[j:j+2,i:i+2]+=TY
            H[i:i+2,j:j+2]+=TY.conj().T
    return H

def left_halfspace_edge(kx,Ly=30,mass=-1.):
    """Finite truncation of exact left-halfspace edge mode.
    Exact in Ly=infinity for abs(m+cos(kx))<1.
    """
    M=mass+np.cos(kx)
    lam=-M
    if abs(lam)>=1: raise ValueError('edge state not normalizable at chosen kx')
    chi=np.array([1,-1],complex)/np.sqrt(2)
    a=np.zeros(2*Ly,complex)
    for y in range(Ly):a[2*y:2*y+2]=(lam**y)*chi
    a/=np.linalg.norm(a)
    energy=-np.sin(kx)
    res=np.linalg.norm(strip_bloch(kx,Ly,mass)@a-energy*a)
    return energy,lam,res
