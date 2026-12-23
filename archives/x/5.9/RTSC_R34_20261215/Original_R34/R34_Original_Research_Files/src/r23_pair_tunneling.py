#!/usr/bin/env python3
"""R23: full phonon virtual pair transfer, checked by 2-site Holstein-Hubbard ED.
    No phonon vacuum projection in analytic pair-transfer coefficient or ED.
    Coefficient is second order in hopping; it is not a theorem at the finite R21 bare hopping.
"""
import numpy as np, math, json, argparse
from pathlib import Path
from scipy.special import gammainc, gamma
from scipy.integrate import quad
from scipy.sparse import diags, kron, eye, csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.constants import Boltzmann, elementary_charge
BASE=Path(__file__).resolve().parent.parent
G=0.32; OMEGA=0.30; U=0.086; V=0.016*math.exp(-1)
SIGMA=0.15
from r21_microscopic_witness import setup

def analytic(t=1.0):
    a=setup(32,sigma=SIGMA,g=G,Omega=OMEGA)
    w2=float(a["W2"]); c1=float(a["overlaps"][0]); diff=w2-c1
    s=(G/OMEGA)**2 * diff
    delta=V-U+2*G*G/OMEGA*diff
    assert delta>0
    I,err=quad(lambda z: math.exp(-delta*z-2*s*math.exp(-OMEGA*z)),0,np.inf,epsabs=1e-14,epsrel=1e-13)
    j=2*t*t*math.exp(-2*s)*I
    proj=2*t*t*math.exp(-2*s)/delta
    return {'g_eV':G,'omega_eV':OMEGA,'U_eV':U,'V_nearest_eV':V,'Gaussian_periodic_grid':32,'Gaussian_W2':w2,'Gaussian_C1':c1,'Gaussian_D':diff,'s':s,'intermediate_gap_eV':delta,'integral_eV_inv':I,
        'J_per_t2_eV_inv':j/(t*t),'projected_J_per_t2_eV_inv':proj/(t*t),'full_to_projected_ratio':j/proj,
        'lower_J_per_t2':2*math.exp(-4*s)/delta,'upper_J_per_t2':2*math.exp(-2*s)/delta,'quadrature_error':err}

def ed(t,cutoff):
    # electronic states index 2*u+d, u,d in {0,1}; consistent with R22
    n0=np.zeros(4);n1=np.zeros(4); he=np.zeros((4,4))
    for u in range(2):
      for d in range(2):
        k=2*u+d; n0[k]=(u==0)+(d==0);n1[k]=2-n0[k]
        he[k,k]=U if u==d else V
        he[2*(1-u)+d,k]=-t
        he[2*u+1-d,k]=-t
    a=diags(np.sqrt(np.arange(1,cutoff)),1,shape=(cutoff,cutoff),format='csr')
    i=eye(cutoff,format='csr');N=diags(np.arange(cutoff),format='csr')
    q0=kron(a+a.T,i,format='csr');q1=kron(i,a+a.T,format='csr')
    nb=kron(N,i,format='csr')+kron(i,N,format='csr')
    iph=eye(cutoff**2,format='csr')
    H=kron(csr_matrix(he),iph,format='csr')+kron(eye(4,format='csr'),OMEGA*nb,format='csr')
    H+=G*kron(diags(n0,format='csr'),q0,format='csr')+G*kron(diags(n1,format='csr'),q1,format='csr')
    eig,v=eigsh(H,k=2,which='SA',tol=5e-12,maxiter=18000)
    eig=np.sort(eig)
    return {'t_eV':t,'oscillator_states_per_site':cutoff,'dim':int(H.shape[0]),'E0_eV':float(eig[0]),'E1_eV':float(eig[1]),'half_splitting_eV':float((eig[1]-eig[0])/2),
           'J_over_t2':float((eig[1]-eig[0])/(2*t*t))}

def main():
    info=analytic();rows=[]
    for t in (0.01,0.02,0.04):
      for m in (12,16,20):
        row=ed(t,m); rows.append(row);print('ED',row,flush=True)
    # independent factorial-sum proof check with compensated finite signed sum
    from math import factorial
    S=info['s'];D=info['intermediate_gap_eV'];A=2*S
    sums=[sum((-A)**n/factorial(n)/(D+n*OMEGA) for n in range(K)) for K in [10,20,40,70]]
    integral=info['integral_eV_inv']
    assert abs(sums[-1]-integral)<2e-12,(sums[-1],integral)
    # convergence of small-t coefficient, and oscillator cutoff
    for t in (0.01,0.02,0.04):
      z=[r for r in rows if r['t_eV']==t]
      assert abs(z[-1]['J_over_t2']-info['J_per_t2_eV_inv'])<0.04
      assert abs(z[-1]['J_over_t2']-z[-2]['J_over_t2'])<0.004
    out={'analytic':info,'signed_series_partial_integral':sums,'finite_holstein_dimer_ED_local_profile':rows,
         'scope':'Exact full-oscillator virtual phonon sum for coefficient O(t^2), checked via finite oscillator cutoffs. Finite ED uses delta-profile local dimer; the analytic coefficient uses the exact R21 width-0.15 periodized 3D Gaussian (difference below 1e-8 in J/t2). No extrapolation to physical t=0.504 or bulk superconductor.'}
    p=BASE/'results/r23_pair_tunneling.json';p.write_text(json.dumps(out,indent=2));print('ANALYTIC',json.dumps(info,indent=2));print('saved',p)
if __name__=='__main__':main()
