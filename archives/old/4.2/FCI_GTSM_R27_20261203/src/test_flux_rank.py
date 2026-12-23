#!/usr/bin/env python3
"""R03 independent consistency checks: actual flux, uniform gauge, translation.
These numerical matrix tests are NOT the analytic flux insertion theorem proof.
"""
import numpy as np
from ed_fci import onebody, fock_hamiltonian
from certify_pi_flux_exact import pi_integer_hamiltonian

def site_orbital_idx(x,y,a,Lx):return 2*(y*Lx+x)+a

def shift_y(Lx,Ly):
    norb=2*Lx*Ly;T=np.zeros((norb,norb),complex)
    for y in range(Ly):
        for x in range(Lx):
            for a in range(2):
                T[site_orbital_idx(x,(y+1)%Ly,a,Lx),site_orbital_idx(x,y,a,Lx)]=1
    return T

def uniform_gauge(Lx,Ly,theta_y):
    H=onebody(Lx,Ly,0,theta_y,0)
    diagonal=[]
    for y in range(Ly):
        for x in range(Lx):diagonal.extend([np.exp(-1j*theta_y*y/Ly)]*2)
    G=np.diag(diagonal)
    return G@H@G.conj().T

def main():
    for (Lx,Ly) in ((2,3),(3,3),(3,4)):
        T=shift_y(Lx,Ly);d=2*Lx*Ly
        diag=np.zeros((d,d),complex)
        for y in range(Ly):
            for x in range(Lx):
                for a in range(2):diag[site_orbital_idx(x,y,a,Lx),site_orbital_idx(x,y,a,Lx)]=np.exp(2j*np.pi*y/Ly)
        for theta in (0.,0.39,1.23,2.6):
            A=uniform_gauge(Lx,Ly,theta);B=uniform_gauge(Lx,Ly,theta+2*np.pi)
            assert np.max(abs(T@A-A@T))<5e-14
            assert np.max(abs(B-diag.conj().T@A@diag))<5e-14
            assert np.max(abs(T@diag@T.conj().T-np.exp(-2j*np.pi/Ly)*diag))<5e-14
    A,B=pi_integer_hamiltonian()
    intH=(np.array(A,dtype=float)+1j*np.array(B,dtype=float))/2
    direct=fock_hamiltonian(2,3,2,2,1,theta_y=np.pi).toarray()
    assert np.max(abs(intH-direct))<1e-14, 'numerical CAR matrix and integer CAR matrix disagree'
    print('PASS: 3 lattice shapes x 4 fluxes, gauge covariance and independent pi-flux CAR matrix comparison')
if __name__=='__main__':main()
